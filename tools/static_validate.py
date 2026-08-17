#!/usr/bin/env python3
from pathlib import Path
import re, sys, json
ROOT=Path(__file__).resolve().parents[1]

def strip_r(text):
    out=[]; i=0; n=len(text); quote=None
    while i<n:
        c=text[i]
        if quote:
            if c=='\\\\' and i+1<n:
                out.extend('  '); i+=2; continue
            if c==quote: quote=None
            out.append(' '); i+=1; continue
        if c in ('"',"'"):
            quote=c; out.append(' '); i+=1; continue
        if c=='#':
            while i<n and text[i]!='\n': out.append(' '); i+=1
            continue
        out.append(c); i+=1
    return ''.join(out)

def balanced(path):
    t=strip_r(path.read_text(errors='replace'))
    pairs={')':'(',']':'[','}':'{'}; st=[]
    for idx,c in enumerate(t):
        if c in '([{': st.append((c,idx))
        elif c in ')]}':
            if not st or st[-1][0]!=pairs[c]: return False,f'mismatch {c} at {idx}'
            st.pop()
    return (not st, '' if not st else f'unclosed {st[-1]}')

checks=[]
rfiles=sorted((ROOT/'R').glob('*.R'))
for p in rfiles:
    ok,msg=balanced(p); checks.append((f'balanced delimiters: R/{p.name}',ok,msg))
ns=(ROOT/'NAMESPACE').read_text()
exports=re.findall(r'^export\(([^)]+)\)',ns,flags=re.M)
allr='\n'.join(p.read_text() for p in rfiles)
for name in exports:
    pat=rf'(?m)^\s*{re.escape(name)}\s*<-\s*function\s*\('
    checks.append((f'export defined: {name}',bool(re.search(pat,allr)),''))
# S3 registrations
for gen,cls in re.findall(r'^S3method\(([^,]+),([^)]+)\)',ns,flags=re.M):
    fname=f'{gen}.{cls}'
    checks.append((f'S3 defined: {fname}',bool(re.search(rf'(?m)^\s*{re.escape(fname)}\s*<-\s*function',allr)),''))
# structural files
for rel in ['DESCRIPTION','NAMESPACE','README.md','NEWS.md','PACKAGE_PLAN.md','ARCHITECTURE.md','STATE_OF_THE_ART.md','IMPLEMENTATION_SUMMARY.md','VALIDATION.md','LOCAL_VALIDATION.md','REFERENCE_VERIFICATION.md','tests/testthat.R']:
    checks.append((f'file exists: {rel}',(ROOT/rel).is_file(),''))
checks.append(('19 English vignettes',len(list((ROOT/'vignettes').glob('[0-9][0-9]-*.Rmd')))==19,str(len(list((ROOT/'vignettes').glob('[0-9][0-9]-*.Rmd'))))))
checks.append(('confidence circle implementation', 'cda_confidence_circles' in allr and 'qchisq' in (ROOT/'R/confidence.R').read_text(),''))
checks.append(('confidence overlap grouping implementation','cda_confidence_groups' in allr and 'overlap_letters' in (ROOT/'R/confidence.R').read_text(),''))
checks.append(('static plot circle integration','confidence="chi-square"' in (ROOT/'vignettes/15-static-graphics.Rmd').read_text() and 'cda_confidence_groups' in (ROOT/'R/plotting.R').read_text(),''))
failed=[x for x in checks if not x[1]]
print(f'canonDiscrim static validation: {len(checks)-len(failed)}/{len(checks)} checks passed')
for label,ok,msg in checks:
    print(('PASS' if ok else 'FAIL'),label,msg)
(ROOT/'inst/metadata/static_validation.json').write_text(json.dumps({'passed':len(checks)-len(failed),'total':len(checks),'failed':[x[0] for x in failed]},indent=2))
sys.exit(1 if failed else 0)
