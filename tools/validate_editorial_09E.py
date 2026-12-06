"""Static bibliographic, HTML, PDF and source-preservation checks; not R execution."""
from pathlib import Path
import argparse,re,json,csv,tarfile,html,collections,sys
import fitz
ap=argparse.ArgumentParser();ap.add_argument('--delivery',type=Path,required=True);ap.add_argument('--previous',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();P=Path(__file__).resolve().parents[1];O=a.delivery
checks=[]
def ck(n,b):checks.append({'check':n,'pass':bool(b)})
ledger=list(csv.DictReader((O/'bibliography_ledger_09E.csv').open()));keys={r['key'] for r in ledger};bib=(P/'vignettes/references.bib').read_text();bk=set(re.findall(r'@\w+\{([^,]+),',bib));ris=(O/'references.ris').read_text();rk=set(re.findall(r'^ID  - (.*)$',ris,re.M));ck('23 unique bibliographic records',len(ledger)==len(keys)==23);ck('BibTeX, RIS and ledger keys coincide',keys==bk==rk);ck('Unique DOI, where available',len({r['doi'].lower() for r in ledger if r['doi']})==sum(bool(r['doi']) for r in ledger));ck('Unconfirmed inherited entry not in active bibliography','ringrose1991simulation' not in bib and '10.1007/BF01890835' not in bib);ck('Corrected Witten DOI','10.1111/j.1467-9868.2011.00783.x' in bib and '10.1198/TECH.2011.08118' not in bib)
links=collections.defaultdict(set)
for r in csv.DictReader((O/'vignette_citation_map.csv').open()):links[r['vignette']].add(r['key'])
ck('All bibliography entries cited in collection',set.union(*links.values())==keys);ck('22 mapped vignettes',len(links)==22)
for name,expected in links.items():
 s=(P/'vignettes'/name).read_text();h=(O/'html_previews'/(Path(name).stem+'.html')).read_text()
 ck('YAML bibliography: '+name,'bibliography: references.bib' in s)
 ck('Source citation keys: '+name,set(re.findall(r'@([a-z][a-z0-9]+)',s))>=expected)
 ck('Rendered reference keys: '+name,set(re.findall(r'id="ref-([^"]+)"',h))==expected)
 ck('No unresolved citeproc marker: '+name,'citation not found' not in h.lower() and not re.search(r'\[@(?:'+'|'.join(keys)+r')\b',h))
 ck('No R execution claim: '+name,'R code has not been executed or knitted' in re.sub(r'\s+', ' ', h))
manual=(O/'canonDiscrim_reference_companion.html').read_text();inv=list(csv.DictReader((O/'example_inventory.csv').open()));reg=list(csv.DictReader((P/'inst/metadata/contracts/api_registry.csv').open()));names={r['function'] for r in reg};ck('104 public registry functions',len(names)==104);ck('313 case IDs',len({r['case_id'] for r in inv})==313)
ck('103 public manual articles',len(re.findall('<article id=',manual))==103)
for r in inv:ck('HTML manual case: '+r['case_id'],'# Case '+r['case_id']+':' in manual)
for n in names:ck('HTML manual function: '+n,n in manual)
for file,expected_outlines in [('canonDiscrim_reference_companion.pdf',103),('canonDiscrim_cheatsheets.pdf',8)]:
 d=fitz.open(O/file);ck('PDF bookmarks: '+file,len(d.get_toc())==expected_outlines)
 if expected_outlines==8:ck('8 sheets on 8 pages',len(d)==8)
 for i,p in enumerate(d):
  ck('PDF populated and within page margins: '+file+' '+str(i+1),len(p.get_text().strip())>100 and all(b[0]>=34 and b[2]<=p.rect.width-34 and b[1]>=9 and b[3]<=p.rect.height-9 for b in p.get_text('blocks')))
 d.close()
# Preserve source code (except roxygen) and all previous tests and help files bytewise.
with tarfile.open(a.previous) as t:
 old={m.name.split('/',1)[1]:t.extractfile(m).read() for m in t.getmembers() if m.isfile() and '/' in m.name}
for rel,b in old.items():
 if rel.startswith('R/') and rel.endswith('.R'):
  filt=lambda x:b'\n'.join(l for l in x.splitlines() if not l.startswith(b"#'"))
  ck('R executable source preserved: '+rel,filt((P/rel).read_bytes())==filt(b))
 elif rel=='NAMESPACE' or rel.startswith('man/') or rel.startswith('tests/'):
  ck('Prior file unchanged: '+rel,(P/rel).read_bytes()==b)
for name in ['static.json','contracts.json','example_validation.json']:
 r=json.loads((O/name).read_text());ck('Existing validator passed: '+name,r['passed']==r['total'])
ck('Five manual-only exceptions resolved',json.loads((O/'example_validation.json').read_text())['manual_only_topics']==[])
result={'scope':'static source, citation, rendered HTML/PDF bounds and preservation checks; R not executed','total':len(checks),'passed':sum(x['pass'] for x in checks),'failed':[x for x in checks if not x['pass']]};a.output.write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2));sys.exit(bool(result['failed']))
