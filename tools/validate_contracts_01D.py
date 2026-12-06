"""Validate design registries and synthetic fixtures; not an R/scientific test."""
from pathlib import Path
import argparse, copy, csv, json, re, sys
from jsonschema import Draft202012Validator
ROOT=Path(__file__).resolve().parents[1]
META=ROOT/'inst/metadata/contracts'
def read(n):
    with (META/n).open(encoding='utf-8',newline='') as f: return list(csv.DictReader(f))
api=read('api_registry.csv'); methods=read('importance_registry.csv'); caps=read('capability_policy.csv'); fields=read('object_fields.csv')
exports=re.findall(r'^export\(([^)]+)\)',(ROOT/'NAMESPACE').read_text(),re.M)
schema=json.loads((META/'importance_row.schema.json').read_text()); fixtures=json.loads((META/'importance_fixtures.json').read_text())
Draft202012Validator.check_schema(schema); v=Draft202012Validator(schema)
checks=[]
def check(label,ok): checks.append({'check':label,'pass':bool(ok)})
def valid(row):
    if not v.is_valid(row): return False
    l,u=row['lower'],row['upper']; n,N=row['R_valid'],row['R_requested']
    if n is not None and (N is None or n>N): return False
    if (l is None)!=(u is None): return False
    if l is not None and (l>u or n is None or n<2 or row['interval_level'] is None or not row['interval_method'] or row['status']!='ok'): return False
    if l is None and (row['interval_method'] is not None or row['interval_level'] is not None): return False
    if row['scope'] in ('pairwise','contrast') and not row['contrast_id']: return False
    return True
check('unique exports match current registry',len(exports)==len(set(exports))==len(api) and set(exports)=={x['function'] for x in api})
for x in api:
    p=ROOT/x['source'];check('source definition: '+x['function'],p.is_file() and bool(re.search(r'^'+re.escape(x['function'])+r'\s*<-\s*function',p.read_text(),re.M)))
check('all seven scientific contracts mapped',{c for x in api for c in x['contracts'].split(';')}=={f'C{i:02d}' for i in range(1,8)})
check('25 baseline methods plus two operational extensions',len(methods)==len({x['method_id'] for x in methods})==27 and {'total_drc_candidate','weighted_parallel_drc'} <= {x['method_id'] for x in methods})
check('schema matches registry methods',set(schema['properties']['method_id']['enum'])=={x['method_id'] for x in methods})
check('nine distinct capability routes',len(caps)==len({x['route'] for x in caps})==9)
for x in caps:
    if x['route'] in ('ridge','shrinkage','resistant','sparse','predictive_only','classical_analytic_weights'):
        check('classical Bartlett excluded: '+x['route'],x['bartlett'] in ('blocked','not_applicable'))
check('13 distinct object fields',len(fields)==len({x['field'] for x in fields})==13)
check('advanced research candidates explicitly pending R validation',all(x['implementation_status']=='implemented_candidate_R_pending' for x in methods if x['method_id'] in ('commonality','subspace_participation')))
check('DRC original definition confirmed; legacy ID retired',all(x['implementation_status']==('source_confirmed_R_pending' if x['method_id']=='total_drc' else 'retired_legacy') for x in methods if x['method_id'] in ('total_drc','total_drc_candidate')))
check('coalition methods implemented as candidates',all(x['implementation_status']=='implemented_candidate_R_pending' for x in methods if x['method_id'] in ('shapley','dominance')))
for i,x in enumerate(fixtures): check(f'valid synthetic fixture {i+1}',valid(x))
negative=[('unknown method',0,{'method_id':'invented'}),('undefined estimate non-null',0,{'status':'undefined','reason':'bad'}),('undefined without reason',2,{'reason':None}),('missing axis',0,{'dimension':None}),('reversed interval',1,{'lower':.9}),('too many valid replicates',1,{'R_valid':101}),('one interval endpoint',1,{'upper':None}),('interval without level',1,{'interval_level':None}),('interval from one replicate',1,{'R_valid':1}),('bootstrap counts without ID',0,{'R_requested':10}),('pair missing ID',0,{'scope':'pairwise'}),('unexpected field',0,{'extra':1})]
for label,i,changes in negative: check('reject: '+label,not valid(dict(fixtures[i],**changes)))
parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path);args=parser.parse_args()
result={'scope':'contract consistency and synthetic transport fixtures only','passed':sum(x['pass'] for x in checks),'total':len(checks),'checks':checks}
print(f"{result['passed']}/{result['total']} checks passed")
for x in checks: print('PASS' if x['pass'] else 'FAIL',x['check'])
if args.output: args.output.write_text(json.dumps(result,indent=2)+'\n')
sys.exit(0 if result['passed']==result['total'] else 1)
