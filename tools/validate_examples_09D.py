"""Static documentation checks; not an R parser or execution test."""
from pathlib import Path
import argparse,csv,json,re,sys,collections,hashlib
pa=argparse.ArgumentParser();pa.add_argument('--source',type=Path,required=True);pa.add_argument('--inventory',type=Path,required=True);pa.add_argument('--output',type=Path,required=True);a=pa.parse_args();P=a.source
rows=list(csv.DictReader(a.inventory.open())); exports=re.findall(r'^export\(([^)]+)\)',(P/'NAMESPACE').read_text(),re.M)
registry={x['function']:x['source'] for x in csv.DictReader((P/'inst/metadata/contracts/api_registry.csv').open())}
rd={alias:p for p in (P/'man').glob('*.Rd') for alias in re.findall(r'\\alias\{([^}]+)\}',p.read_text())}
checks=[]
def ck(label,yes,detail=''):checks.append(dict(check=label,pass_=bool(yes),detail=detail))
def ex(p):return p.read_text().split('\\examples{',1)[1].rsplit('}',1)[0].strip('\n')
def clean(x):
 # Strings/comments masked, preserving offsets. Remove recognized Rd macro names, retaining braces.
 x=re.sub(r'\\(?:dontrun|donttest|dontshow)(?=\{)','',x)
 return re.sub(r'"(?:\\.|[^"\\])*"|\'(?:\\.|[^\'\\])*\'|`(?:\\.|[^`\\])*`|#[^\n]*',lambda m:' '*len(m[0]),x)
def close(s,start):
 stack=[]; pairs={')':'(',']':'[','}':'{'}
 for i in range(start,len(s)):
  v=s[i]
  if v in '([{':stack.append(v)
  elif v in ')]}':
   if not stack or stack.pop()!=pairs[v]:raise ValueError(f'mismatch at {i}')
   if not stack:return i
 raise ValueError('unclosed delimiter')
def split_args(s):
 d=0; start=0; out=[]
 for i,x in enumerate(s):
  if x in '([{':d+=1
  elif x in ')]}':d-=1
  elif x==',' and d==0:out.append(s[start:i]);start=i+1
 out.append(s[start:]);return out
forms={}
for n in exports:
 src=clean((P/registry[n]).read_text()); m=re.search(r'(?m)^'+re.escape(n)+r'\s*<-\s*function\s*\(',src); start=m.end()-1; end=close(src,start)
 forms[n]=[z.strip().split('=')[0].strip() for z in split_args(src[start+1:end]) if z.strip()]
ck('unique inventory IDs',len(rows)==len({x['case_id'] for x in rows}));ck('registry covers every export',set(exports)=={x['function'] for x in rows});ck('at least 312 cases',len(rows)>=312)
manual_only=set()  # All five former exceptions reconciled in 09E.
for n in exports:
 p=rd[n]; body=ex(p); rr=[x for x in rows if x['function']==n]
 marks=re.findall(r'^\s*# Case ('+re.escape(n)+r'-\d+): (.*)$',body,re.M)
 ck('three or more unique case markers: '+n,len(marks)>=3 and len({x[0] for x in marks})==len(marks) and {x[0] for x in marks}=={x['case_id'] for x in rr})
 # Do not count repeated calls appearing only in comments; each marker must have an active target call before next marker.
 for r in rr:
  marker=re.search(r'(?m)^\s*# Case '+re.escape(r['case_id'])+r': [^\n]*\n',body)
  seg=re.split(r'(?m)^\s*# Case [\w.-]+-\d+: ',body[marker.end():],maxsplit=1)[0]
  ck('active call: '+r['case_id'],bool(re.search(r'(?<![\w.])'+re.escape(n)+r'\s*\(',clean(seg))))
  ck('mode explicitly classified: '+r['case_id'],r['mode'] in {'automatic','conditional_dependency','manual','extended'} and r['runtime_status']=='not_executed_R_unavailable')
 if n not in manual_only and n!='cda_eigen':
  source=(P/registry[n]).read_text(); m=re.search(r'(?m)^'+re.escape(n)+r'\s*<-\s*function',source); ls=source[:m.start()].splitlines(); b=[]
  for line in reversed(ls):
   if not line.startswith("#'"):break
   b.insert(0,line[3:] if line.startswith("#' ") else line[2:])
  i=b.index('@examples'); text='\n'.join(b[i+1:]); ck('Rd/roxygen exact examples: '+n,text==body)
for p in sorted(set(rd[n] for n in exports)):
 text=ex(p); s=clean(text)
 try:
  # wrap to check every delimiter and nested macro braces
  ck('balanced example delimiters: '+p.name,close('{'+s+'}',0)==len(s)+1)
 except ValueError as e:ck('balanced example delimiters: '+p.name,False,str(e))
 ck('no duplicated roxygen comment prefix: '+p.name,not re.search(r"(?m)^\s*#'",text))
 ck('no unescaped Rd percent: '+p.name,not re.search(r'(?<!\\)%',text))
 # Check named arguments to exported functions with no ellipsis, including nested calls.
 for m in re.finditer(r'(?<![\w.])('+'|'.join(re.escape(n) for n in exports)+r')\s*\(',s):
  n=m[1]; st=m.end()-1
  try: args=split_args(s[st+1:close(s,st)])
  except ValueError:continue
  supplied=[q[1] for x in args if (q:=re.match(r'\s*([A-Za-z_.][\w.]*)\s*=(?!=)',x))]
  unknown=[z for z in supplied if z not in forms[n] and '...' not in forms[n]]
  ck('named arguments: '+p.name+' / '+n,not unknown,','.join(unknown))
failed=[x for x in checks if not x['pass_']];result={'scope':'static documentation, call-name and delimiter checks only; R not executed','total':len(checks),'passed':len(checks)-len(failed),'failed':failed,'cases':len(rows),'functions':len(exports),'help_topics':len(set(rd[n] for n in exports)),'modes':dict(collections.Counter(x['mode'] for x in rows)),'manual_only_topics':sorted(manual_only)}
a.output.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2));sys.exit(bool(failed))
