"""Convert Rmd source to standalone HTML reading previews, without executing R."""
from pathlib import Path
import argparse, re, subprocess, tempfile, html, csv, base64
ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,required=True);a=ap.parse_args();a.out=a.out.resolve();a.out.mkdir(parents=True,exist_ok=True)
root=Path(__file__).resolve().parents[1];v=root/'vignettes'; items=[]
style='''body{max-width:920px;margin:0 auto;padding:2rem 1.2rem;color:#20374a;font-family:system-ui,sans-serif;line-height:1.65} h1,h2,h3{line-height:1.25;color:#12344d} h2{border-bottom:1px solid #cdd8de;padding-bottom:.3em;margin-top:2.1rem} pre{background:#f3f6f8;border:1px solid #d5e0e7;border-radius:5px;padding:1rem;overflow:auto;font-size:13px} code{font-family:Consolas,monospace} img,svg{max-width:100%;height:auto} table{border-collapse:collapse;width:100%;font-size:14px} th,td{padding:.55rem;border-bottom:1px solid #d5e0e7;text-align:left;vertical-align:top} th{background:#eff4f6} nav{border:1px solid #d5e0e7;padding:.75rem 1.1rem} blockquote{border-left:4px solid #c08a22;margin:1rem 0;padding:.5rem 1rem;background:#faf7ef} figure{margin:1.5rem 0} figcaption{font-size:.9em;color:#475c69}'''
# Preserve the original 09C SVG bytes instead of Pandoc's inline SVG rewrite:
# each image has isolated marker IDs, accessibility metadata and responsive sizing.
asset_dir=v/'figures/infographics'
assets={row['id']:asset_dir/row['filename'] for row in csv.DictReader((asset_dir/'index.csv').open(encoding='utf-8'))} if (asset_dir/'index.csv').exists() else {}
def preserve_svg(match):
 block=match.group(0)
 title=re.search(r'<title[^>]*>(\d{2})\. ',block)
 if not title or title.group(1) not in assets:return block
 source=assets[title.group(1)].read_bytes()
 alt=re.search(r'\balt="([^"]*)"',block)
 return '<img src="data:image/svg+xml;base64,'+base64.b64encode(source).decode('ascii')+'" alt="'+(alt.group(1) if alt else 'Infographic '+title.group(1))+'" style="width:100%;height:auto" />'
with tempfile.TemporaryDirectory() as temp:
 t=Path(temp);css=t/'style.css';css.write_text(style)
 for f in sorted(v.glob('v[0-9][0-9]-*.Rmd')):
  raw=f.read_text();title=re.search(r'^title: "(.*?)"',raw,re.M).group(1)
  body=re.sub(r'\A---\n.*?\n---\n','',raw,count=1,flags=re.S)
  body=re.sub(r'(?m)^```\{r[^\n]*\}\s*$', '```r',body)
  text='---\ntitle: '+repr(title)+'\nlang: en\n---\n\n> **READING PREVIEW.** R code has not been executed or knitted. Existing independent reference figures are explicitly labeled. Use the Rmd source for local validation.\n\n'+body
  md=t/'input.md';md.write_text(text)
  dest=a.out/(f.stem+'.html');subprocess.run(['pandoc',str(md),'--from=markdown','--citeproc','--bibliography='+str(v/'references.bib'),'--to=html5','--standalone','--embed-resources','--mathml','--toc','--css',str(css),'--resource-path='+str(v),'-o',str(dest)],cwd=v,check=True,capture_output=True)
  dest.write_text(re.sub(r"<svg\b.*?</svg>",preserve_svg,dest.read_text(encoding="utf-8"),flags=re.S),encoding="utf-8")
  items.append((dest.name,title))
 index='<!doctype html><html lang="en"><meta charset="utf-8"><title>canonDiscrim tutorials</title><style>'+style+'</style><h1>canonDiscrim 0.8.0.9005 | Reading previews</h1><p>22 English source-based tutorials with 40 indexed teaching infographics. No R execution or knitted output. Start with the integrated tutorial.</p><ol>'+''.join(f'<li><a href="{html.escape(n)}">{html.escape(t)}</a></li>' for n,t in items)+'</ol></html>'
 (a.out/'index.html').write_text(index)
 print(f'{len(items)} standalone reading previews generated (R not executed).')
