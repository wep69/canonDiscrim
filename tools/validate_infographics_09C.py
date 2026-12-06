#!/usr/bin/env python3
"""Validate 09C assets; optional delivered atlas and reading previews. No R execution."""
from pathlib import Path
import argparse, csv, json, re, hashlib, base64, xml.etree.ElementTree as ET
from html.parser import HTMLParser
p=argparse.ArgumentParser(); p.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1]); p.add_argument('--delivery',type=Path); p.add_argument('--out',type=Path); a=p.parse_args()
r=a.root; f=r/'vignettes/figures/infographics'; rows=list(csv.DictReader((f/'index.csv').open(encoding='utf-8'))); checks=[]
def check(label,test):
    checks.append({'check':label,'passed':bool(test)})
    if not test: print('FAIL',label)
class Images(HTMLParser):
    def __init__(self): super().__init__(); self.images=[]; self.ids=set(); self.links=[]
    def handle_starttag(self,tag,attrs):
        d=dict(attrs)
        if tag=='img': self.images.append(d)
        if 'id' in d: self.ids.add(d['id'])
        if tag=='a' and 'href' in d: self.links.append(d['href'])
ns={'s':'http://www.w3.org/2000/svg'}
check('40 unique sequential SVG identifiers',[x['id'] for x in rows]==[f'{i:02}' for i in range(1,41)])
check('exact SVG file set', {x['filename'] for x in rows}=={p.name for p in f.glob('*.svg')})
check('37 conceptual and 3 numerical references',sum(x['kind']=='conceptual' for x in rows)==37 and sum(x['kind']=='independent_reference_data' for x in rows)==3)
exports=set(re.findall(r'(?m)^export\(([^)]+)\)',(r/'NAMESPACE').read_text()))
refs={x.strip() for row in rows for x in row['functions'].split(';')}; check('all 74 linked names are public exports',len(refs)==74 and refs<=exports)
allv={v.name[:3]:v for v in (r/'vignettes').glob('v*.Rmd')}; actual_links=[]
for row in rows:
    s=f/row['filename']; xml=ET.parse(s).getroot(); text=s.read_text(encoding='utf-8')
    check(s.name+' vector dimensions and accessible metadata',xml.get('viewBox')=='0 0 1440 900' and xml.find('s:title',ns) is not None and xml.find('s:desc',ns) is not None)
    check(s.name+' no external assets or raster images',not xml.findall('.//s:image',ns) and not re.search(r'(?:href|src)=[\"\']https?://',text))
    expect={f'v{int(v):02}' for v in row['vignettes'].split(',')}
    got={k for k,v in allv.items() if f'figures/infographics/{s.name})' in v.read_text(encoding='utf-8')}
    check(s.name+' correct vignette links',got==expect)
    actual_links.extend((k,s.name) for k in got)
check('all 22 vignettes and 92 link instances',len(allv)==22 and len({k for k,_ in actual_links})==22 and len(actual_links)==92)
if a.delivery:
    d=a.delivery
    atlas=Images();atlas.feed((d/'canonDiscrim_atlas_40_infographics.html').read_text(encoding='utf-8'))
    def decode(i):return base64.b64decode(i['src'].split(',',1)[1])
    check('HTML atlas 40 self-contained SVGs with alt text',len(atlas.images)==40 and all(i.get('alt') and i['src'].startswith('data:image/svg+xml;base64,') for i in atlas.images))
    check('HTML atlas SVG bytes identical to sources',all(decode(i)==(f/row['filename']).read_bytes() for i,row in zip(atlas.images,rows)))
    check('HTML atlas internal anchors resolve',all(h[1:] in atlas.ids for h in atlas.links if h.startswith('#')))
    previews=list((d/'html_previews').glob('v*.html')); check('22 HTML vignette previews',len(previews)==22)
    for preview in previews:
        parser=Images();parser.feed(preview.read_text(encoding='utf-8')); hashed=set()
        for i in parser.images:
            if i.get('src','').startswith('data:image/svg+xml;base64,'):
                hashed.add(hashlib.sha256(decode(i)).hexdigest())
        expected=[f/name for k,name in actual_links if k==preview.name[:3]]
        check(preview.name+' all linked SVGs embedded',all(hashlib.sha256(s.read_bytes()).hexdigest() in hashed for s in expected))
    import fitz
    pdf=fitz.open(d/'canonDiscrim_atlas_40_infographics.pdf')
    check('PDF 40 pages and 40 bookmarks',len(pdf)==40 and len(pdf.get_toc())==40)
    check('PDF contains no raster images',all(not page.get_images() for page in pdf))
    for i,page in enumerate(pdf):
        words=page.get_text('words'); check(f'PDF page {i+1:02} extractable text within page',bool(words) and all(page.rect.contains(fitz.Rect(w[:4])) for w in words))
result={'scope':'asset integrity and source linkage, not R or scientific validation','passed':sum(c['passed'] for c in checks),'total':len(checks),'checks':checks}
if a.out:a.out.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
print(f"{result['passed']}/{result['total']} checks passed")
raise SystemExit(0 if result['passed']==result['total'] else 1)
