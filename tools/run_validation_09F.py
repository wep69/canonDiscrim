#!/usr/bin/env python3
"""Local candidate validation. No network installation, no release certification."""
import argparse, csv, hashlib, json, os, re, shutil, subprocess, sys, time
from pathlib import Path
VERSION = '0.9.0'

def stages(profile, r, rs, source, out, lib, n):
    py=sys.executable; t=source/'tools'; meta=source/'inst/metadata/phase09/09D/example_inventory.csv'
    def S(id,cmd,depends=(),timeout=1800,cwd=source,marker=None):
        return dict(id=id,cmd=[str(x) for x in cmd],depends=list(depends),timeout=timeout,cwd=str(cwd),marker=marker)
    def script(f,*a): return [rs,'--vanilla',t/f,*a]
    def local(mode): return script('validate_candidate_09F.R',mode,out)
    s=[S('static',[py,t/'static_validate.py','--output',out/'static.json']),
       S('contract_schema',[py,t/'validate_contracts_01D.py','--output',out/'contracts.json']),
       S('validator_tests',[py,t/'test_static_validator.py']),
       S('examples_static',[py,t/'validate_examples_09D.py','--source',source,'--inventory',meta,'--output',out/'examples_static.json']),
       S('infographics_static',[py,t/'validate_infographics_09C.py','--root',source,'--out',out/'infographics_static.json'])]
    if profile=='static': return s
    s += [S('preflight',local('preflight'),marker='STAGE_COMPLETED'),
          S('install',[r,'CMD','INSTALL','--library='+str(lib),source],['preflight']),
          S('identity',local('identity'),['install'],marker='STAGE_COMPLETED'),
          S('unit_tests',local('tests'),['identity'],timeout=7200,marker='STAGE_COMPLETED'),
          S('scientific_contracts',local('contracts'),['identity'],marker='STAGE_COMPLETED'),
          S('strata_fixture',script('validate_07D_extension.R'),['identity']),
          S('predictive_fixture',script('validate_08BCD.R'),['identity']),
          S('external_benchmarks',script('validate_09A.R',out/'benchmark_R.csv'),['identity'])]
    if profile=='smoke': return s
    # Build before creating vignette output in source. Build in separate output dir.
    s += [S('build',[r,'CMD','build',source],['identity'],timeout=10800,cwd=out),
          S('check',[r,'CMD','check','--as-cran',out/f'canonDiscrim_{VERSION}.tar.gz'],['build'],timeout=21600,cwd=out),
          S('nonseparable_fixture',script('validate_07D234.R'),['identity'],timeout=14400),
          S('calibration_pilot',script('validate_07D5E08A.R',n),['identity'],timeout=14400),
          S('roxygen',script('validate_editorial_09E.R',source),['identity'],timeout=3600),
          S('official_manual',[r,'CMD','Rd2pdf','--force','--no-preview','--output='+str(out/'canonDiscrim-manual.pdf'),source],['identity'],timeout=3600),
          S('help_examples',script('run_examples_09D.R','--extended','--slow'),['identity'],timeout=21600),
          S('vignettes',script('validate_09B.R'),['identity'],timeout=14400)]
    return s

def execute(s,env,out,status):
    if any(status.get(x)!='completed' for x in s['depends']): return ('blocked',None,0,'Prerequisite did not complete')
    log=out/(s['id']+'.log'); start=time.monotonic()
    try:
        with log.open('wb') as f:
            p=subprocess.run(s['cmd'],cwd=s['cwd'],env=env,stdout=f,stderr=subprocess.STDOUT,timeout=s['timeout'],check=False)
        ok=p.returncode==0 and (not s['marker'] or s['marker'] in log.read_text(errors='replace').splitlines())
        # A successful command is not equivalent to a scientifically passed gate.
        return ('completed' if ok else 'failed',p.returncode,round(time.monotonic()-start,3),'Inspect output and internal ledgers')
    except subprocess.TimeoutExpired: return ('timeout',None,round(time.monotonic()-start,3),'Inspect surviving child processes before retry')
    except OSError as e: return ('unavailable',None,round(time.monotonic()-start,3),str(e))

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--source',type=Path,default=Path(__file__).resolve().parents[1]); ap.add_argument('--out',type=Path,required=True); ap.add_argument('--profile',choices=['static','smoke','full'],default='smoke'); ap.add_argument('--r',default='R'); ap.add_argument('--rscript',default='Rscript'); ap.add_argument('--dependencies',type=Path,help='Optional dedicated preinstalled dependency library'); ap.add_argument('--simulation-n',type=int,default=100); ap.add_argument('--plan',action='store_true'); a=ap.parse_args()
    if a.simulation_n<1: ap.error('simulation-n must be positive')
    src=a.source.resolve(); out=a.out.resolve(); copy=out/'source'; lib=out/'library'
    if out==src or src in out.parents or out in src.parents: ap.error('Use a new output directory outside source and not its ancestor')
    if not re.search(r'(?m)^Version: 0\.9\.0\s*$',(src/'DESCRIPTION').read_text()): ap.error('Expected source version 0.9.0')
    r=shutil.which(a.r) or a.r; rs=shutil.which(a.rscript) or a.rscript
    plan=stages(a.profile,r,rs,copy,out,lib,a.simulation_n)
    if a.plan: print(json.dumps(plan,indent=2)); return 0
    if a.dependencies and not a.dependencies.is_dir(): ap.error('Dependency library does not exist')
    out.mkdir(parents=True,exist_ok=False); lib.mkdir(); shutil.copytree(src,copy)
    env=os.environ.copy(); env['R_LIBS_USER']=str(lib); env['CANONDISCRIM_EXPECTED_VERSION']=VERSION
    # Dependency library is separate from the candidate installation.
    env['R_LIBS']=os.pathsep.join([str(lib)]+([str(a.dependencies.resolve())] if a.dependencies else []))
    env['PYTHONUTF8']='1'; env['R_PROFILE_USER']=str(out/'nonexistent.Rprofile'); env['R_ENVIRON_USER']=str(out/'nonexistent.Renviron')
    (out/'plan.json').write_text(json.dumps(plan,indent=2),encoding='utf-8')
    manifest={p.relative_to(src).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(src.rglob('*')) if p.is_file()}
    (out/'source_hashes.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    rows=[]; status={}
    for s in plan:
        print('Running',s['id'],flush=True); st,code,sec,note=execute(s,env,out,status); status[s['id']]=st
        rows.append(dict(stage=s['id'],status=st,exit_code=code,seconds=sec,note=note))
        with (out/'stage_ledger.csv').open('w',newline='',encoding='utf-8') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    (out/'summary.json').write_text(json.dumps(dict(version=VERSION,profile=a.profile,stages=status,release_certified=False,manual_review_required=True),indent=2),encoding='utf-8')
    return int(any(x!='completed' for x in status.values()))
if __name__=='__main__': sys.exit(main())
