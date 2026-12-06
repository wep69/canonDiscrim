"""Generate editable SVG diagrams from reviewed English content and frozen reference CSVs.
No R execution. Optional atlas build: pip install pillow cairosvg pymupdf.
Run from any directory; writes only specified paths. No external network resources.
"""
from pathlib import Path
import argparse,csv,html,re,json,statistics,math,os
from PIL import ImageFont
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
META=ROOT/'inst/metadata/phase09/09C'
ap=argparse.ArgumentParser();ap.add_argument('--meta',type=Path,default=META);ap.add_argument('--svg-dir',type=Path,default=ROOT/'vignettes/figures/infographics');ap.add_argument('--atlas',type=Path);a=ap.parse_args();META=a.meta
a.svg_dir.mkdir(parents=True,exist_ok=True)
W,H=1440,900
NAVY='#13344B'; INK='#20374A'; MUTED='#465E70'; BLUE='#166D9C'; TEAL='#127C78'; OCHRE='#92600C'; PURPLE='#705297'; RED='#A14043'; LINE='#B6C9D2'; PAPER='#F5F8FA'; WHITE='#FFFFFF'
ACCENTS={'Foundations':BLUE,'Diagnostics and geometry':TEAL,'Variable attribution':PURPLE,'Advanced attribution':PURPLE,'Bootstrap and stability':OCHRE,'Scientific graphics':BLUE,'Experimental design':TEAL,'Modern prediction':OCHRE,'Reproducibility':NAVY}
FONT='DejaVu Sans'; FONTDIR=Path(os.environ.get('CANONDISCRIM_FONT_DIR','/usr/share/fonts/truetype/dejavu')); FREG=FONTDIR/'DejaVuSans.ttf'; FBOLD=FONTDIR/'DejaVuSans-Bold.ttf'
# Pillow locates these fonts by family name on other supported systems if paths differ.
def font(s,b=False):
    path=Path(FBOLD if b else FREG)
    return ImageFont.truetype(str(path) if path.exists() else ('DejaVuSans-Bold.ttf' if b else 'DejaVuSans.ttf'),s)
def width(t,s,b=False): return font(s,b).getlength(t)
def wrap(t,s,w,b=False):
    lines=[]; line=''
    for word in t.split():
        v=(line+' '+word).strip()
        if width(v,s,b)>w and line: lines.append(line);line=word
        else: line=v
        if width(line,s,b)>w: raise ValueError(('word too wide',word,w))
    if line: lines.append(line)
    return lines

def esc(t):return html.escape(str(t),quote=True)
def fmt(v):return f'{v:.3f}'
class SVG:
    def __init__(self,title,description):
        self.s=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" role="img" aria-labelledby="title desc"><title id="title">{esc(title)}</title><desc id="desc">{esc(description)}</desc><defs><marker id="arr" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="8" markerHeight="8" orient="auto-start-reverse"><path d="M 0 0 L 10 5 L 0 10 z" fill="{MUTED}"/></marker></defs>'];self.bounds=[]
    def rect(self,x,y,w,h,fill=WHITE,stroke='none',r=12,sw=1): self.s.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')
    def line(self,x1,y1,x2,y2,c=LINE,sw=3,arr=False,dash=False):self.s.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="{sw}"'+(' marker-end="url(#arr)"' if arr else '')+(' stroke-dasharray="8 6"' if dash else '')+'/>')
    def circle(self,x,y,r,c):self.s.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c}"/>')
    def text(self,x,y,t,size=25,fill=INK,b=False,anchor='start'):
        tw=width(t,size,b); x0=x if anchor=='start' else x-tw/2 if anchor=='middle' else x-tw
        assert x0>=0 and x0+tw<=W+1 and y-size>=0 and y+size*.32<=H, (t,x0,y,tw)
        self.s.append(f'<text x="{x}" y="{y}" font-family="{FONT}, sans-serif" font-size="{size}" font-weight="{700 if b else 400}" fill="{fill}" text-anchor="{anchor}">{esc(t)}</text>')
    def para(self,x,y,t,w,size=24,fill=INK,b=False,step=None,limit=None):
        step=step or size*1.34
        lines=wrap(t,size,w,b)
        if limit is not None and y+(len(lines)-1)*step+size*.30>limit:raise ValueError(('text overflow',t,lines,y,limit))
        for i,l in enumerate(lines):self.text(x,y+i*step,l,size,fill,b)
        return y+(len(lines)-1)*step
    def card(self,x,y,w,h,title,body,c,tag):
        self.rect(x,y,w,h,WHITE,LINE,14,1.5);self.rect(x,y,8,h,c,r=4)
        self.text(x+23,y+28,tag,16,c,True)
        last=self.para(x+23,y+65,title,w-46,27,NAVY,True,32,limit=y+h-80)
        self.para(x+23,last+40,body,w-46,23,INK,False,31,limit=y+h-14)
    def save(self,p):p.write_text('\n'.join(self.s+['</svg>']),encoding='utf-8')

def readcsv(name):
    with (META/'data'/name).open(newline='') as f:return list(csv.DictReader(f))

def chart_drc(g,nodes):
    data=sorted([r for r in readcsv('drc_benchmark_reference.csv') if r['scenario']=='iris' and r['axis']=='1'],key=lambda r:int(r['variable']))
    assert len(data)==4 and abs(sum(float(r['parallel_drc']) for r in data)-1)<1e-9
    g.text(66,227,'Iris • first canonical axis • independent Python reference',24,MUTED,True)
    labels=['Sepal length','Sepal width','Petal length','Petal width']
    for x,t in [(300,'Parallel DRC (signed)'),(885,'Total DRC (magnitude)')]:g.text(x,283,t,24,NAVY,True)
    # Both panels use same horizontal length per unit but separate zero baselines.
    z=390;z2=900; scale=480; g.line(z,314,z,574,MUTED,2);g.line(z2,314,z2,574,MUTED,2)
    for i,(r,label) in enumerate(zip(data,labels)):
        y=341+i*67;v=float(r['parallel_drc']);t=float(r['total_drc']);g.text(66,y+18,label,23,INK,True)
        g.rect(min(z,z+v*scale),y,abs(v)*scale,32,RED if v<0 else TEAL,r=3)
        g.text(z+v*scale+9 if v>=0 else z+v*scale-9,y+24,fmt(v),21,INK,True,'start' if v>=0 else 'end')
        g.rect(z2,y,t*scale,32,BLUE,r=3);g.text(z2+t*scale+9,y+24,fmt(t),21,INK,True)
    for z0,ticks in [(z,[-.1,0,.25,.5,.75]),(z2,[0,.25,.5,.75])]:
        for t in ticks:g.line(z0+t*scale,578,z0+t*scale,586,MUTED,1);g.text(z0+t*scale,610,f'{t:g}',18,MUTED,False,'middle')
    g.text(66,651,'Parallel sum = 1.000   •   Total DRC is not constrained to sum to one.',23,NAVY,True)

def chart_coverage(g,nodes):
    d=[r for r in readcsv('coverage_summary.csv') if r['variable']=='1'];d.sort(key=lambda r:int(r['n']));assert len(d)==2
    g.text(66,228,'07D.5 block-resampling pilot • variable 1 • 100 experiments per scenario',24,MUTED,True)
    x0=312;scale=980; target=x0+.95*scale
    g.text(target,266,'95% nominal',22,OCHRE,True,'end')
    for i,r in enumerate(d):
        v=float(r['coverage']);n=int(r['N']);se=float(r['MCSE']);y=335+i*132
        assert abs(se-math.sqrt(v*(1-v)/n))<1e-10
        g.text(66,y+27,f"{r['n']} blocks",28,NAVY,True);g.rect(x0,y,scale,48,'#E1E9ED',r=4);g.rect(x0,y,v*scale,48,TEAL,r=4);g.text(x0+v*scale-14,y+33,f'{v*100:.0f}%',26,WHITE,True,'end');g.text(x0,y+79,f'Monte Carlo SE: {se*100:.2f} percentage points',23,MUTED)
    g.line(target,278,target,554,OCHRE,4,dash=True)
    for t in [0,.25,.5,.75,1]:g.line(x0+t*scale,563,x0+t*scale,572,MUTED,1);g.text(x0+t*scale,600,f'{t*100:.0f}%',20,MUTED,False,'middle')
    g.text(66,650,'Observed coverage of nominal 95% pointwise Parallel DRC intervals.',23,NAVY,True)

def chart_leakage(g,nodes):
    d=readcsv('leakage_reference.csv');assert len(d)==30
    a=statistics.mean(float(r['global_screen']) for r in d);b=statistics.mean(float(r['training_screen']) for r in d)
    g.text(66,225,'Outer evaluation → inner training-only screen/tune → untouched prediction',25,NAVY,True)
    for i,(t,body) in enumerate(nodes):g.card(66+i*444,259,420,194,t,body,[BLUE,TEAL,PURPLE][i],f'0{i+1}')
    for x in (486,930):g.line(x,351,x+23,351,MUTED,2,True)
    g.text(66,484,'No-signal simulation • 30 datasets • mean held-out accuracy',23,MUTED,True)
    x0=425;scale=872
    for i,(label,v,c) in enumerate([('Screen before split',a,RED),('Training-only screen',b,TEAL)]):
        y=520+i*61;g.text(66,y+27,label,25,INK,True);g.rect(x0,y,scale,36,'#E1E9ED',r=4);g.rect(x0,y,v*scale,36,c,r=4);g.text(x0+v*scale-9,y+26,f'{v*100:.1f}%',22,WHITE,True,'end')
    for t in [0,.25,.5,.75,1]:g.text(x0+t*scale,665,f'{t*100:.0f}%',18,MUTED,False,'middle')

# Diagram geometries are illustrative, not calculated datasets. The labels and
# relationships carry the statistical meaning, not the lengths or coordinates.
def ellipse(g,x,y,rx,ry,c,angle=0,dashed=False):
    g.s.append(f'<ellipse cx="{x}" cy="{y}" rx="{rx}" ry="{ry}" transform="rotate({angle} {x} {y})" fill="none" stroke="{c}" stroke-width="4"'+(' stroke-dasharray="10 7"' if dashed else '')+'/>')
def cross(g,x,y,c):
    g.line(x-9,y,x+9,y,c,4);g.line(x,y-9,x,y+9,c,4)
def mini(g,x,y,w,h,label,body,c):
    g.rect(x,y,w,h,WHITE,LINE,9,1.2);g.rect(x,y,6,h,c,r=2)
    yy=g.para(x+17,y+27,label,w-34,22,NAVY,True,26,limit=y+h-45)
    g.para(x+17,yy+28,body,w-34,20,INK,False,23,limit=y+h-9)
def schematic(g,num,nodes):
    g.rect(66,242,664,420,WHITE,LINE,14,1.5)
    g.text(86,272,'SCHEMATIC • not measured data',17,MUTED,True)
    h=128 if len(nodes)==3 else 100
    for i,(t,b) in enumerate(nodes):mini(g,752,242+i*(h+12),622,h,t,b,[BLUE,TEAL,PURPLE,OCHRE][i])
    if num=='02':
        # elongated clouds are separated vertically: PCA captures within-group spread
        for j,(y,c) in enumerate([(386,TEAL),(512,BLUE)]):
            ellipse(g,392,y,242,41,c)
            for k,(dx,dy) in enumerate([(-195,5),(-140,-10),(-80,18),(-24,-18),(45,13),(106,-8),(180,6)]):g.circle(392+dx,y+dy,6,c)
        g.line(125,447,668,447,NAVY,3,True);g.text(651,434,'PCA',21,NAVY,True,'end')
        g.line(392,600,392,307,PURPLE,3,True);g.text(405,319,'CDA',21,PURPLE,True)
        g.text(88,640,'Directions are illustrative, not fitted.',20,MUTED)
    elif num=='03':
        g0=(387,456); cross(g,*g0,NAVY);g.text(397,482,'grand mean',20,NAVY,True)
        for x,y,c in [(200,359,TEAL),(561,367,BLUE),(391,571,PURPLE)]:
            ellipse(g,x,y,85,42,c);cross(g,x,y,c);g.line(g0[0],g0[1],x,y,c,3,True)
            for dx,dy in [(-60,-8),(-35,18),(35,-16),(65,8)]:g.circle(x+dx,y+dy,6,c)
            g.line(x+65,y+8,x,y,c,2,True)
        g.text(86,626,'H: mean differences  •  E: within-group differences',19,NAVY,True)
    elif num=='13':
        o=(164,555); z=(641,555); w=(164,341)
        g.line(*o,*w,TEAL,4,True);g.line(*w,*z,BLUE,4,True);g.line(*o,*z,NAVY,5,True)
        g.text(177,332,'component w₁',22,TEAL,True);g.text(402,395,'component w₂',22,BLUE,True);g.text(425,587,'score z = w₁ + w₂',22,NAVY,True)
        g.line(164,536,183,536,MUTED,2);g.line(183,536,183,555,MUTED,2);g.circle(*o,5,INK)
        g.para(86,618,'Here w₁ is orthogonal to z: its Parallel DRC is zero but its Total DRC is positive.',624,19,MUTED,False,24,limit=652)
    elif num=='17':
        coords={'empty':(396,330),'A':(230,436),'B':(561,436),'AB':(396,553)}
        for u,v in [('empty','A'),('empty','B'),('A','AB'),('B','AB')]:
            x,y=coords[u];xx,yy=coords[v];g.line(x,y+26,xx,yy-26,BLUE if v=='A' or u=='B' else TEAL,3,True)
        for t,(x,y) in coords.items():
            g.rect(x-71,y-25,142,50,'#E8F1F4',LINE,9);g.text(x,y+8,{'empty':'∅','AB':'{A, B}'}.get(t,'{'+t+'}'),24,NAVY,True,'middle')
        g.text(86,626,'Both addition orders enter the Shapley average.',20,MUTED)
    elif num=='24':
        for x,title in [(235,'Reference'),(557,'Replicate')]:
            g.text(x,326,title,24,NAVY,True,'middle');g.line(x-108,477,x+112,477,LINE,1);g.line(x,582,x,365,LINE,1)
        g.line(235,477,335,477,BLUE,4,True);g.text(335,465,'Can1',20,BLUE,True,'end');g.line(235,477,235,377,TEAL,4,True);g.text(248,390,'Can2',20,TEAL,True)
        g.line(557,477,557,577,TEAL,4,True);g.text(570,568,'Can1',20,TEAL,True);g.line(557,477,657,477,BLUE,4,True);g.text(657,465,'Can2',20,BLUE,True,'end')
        g.text(87,615,'Match replicate Can2 → reference Can1;',20,NAVY,True);g.text(87,643,'reverse replicate Can1 → reference Can2.',20,NAVY,True)
    elif num=='29':
        g.line(103,467,693,467,LINE,2,True);g.line(398,627,398,311,LINE,2,True)
        ellipse(g,398,467,142,83,BLUE,-18);ellipse(g,398,467,242,57,TEAL,-28);cross(g,398,467,NAVY)
        g.text(505,527,'E: error',23,BLUE,True);g.text(545,340,'H: hypothesis',23,TEAL,True)
        g.text(90,640,'Same origin, axes and effect-size scale.',20,NAVY,True)
    elif num=='30':
        g.line(102,480,688,480,LINE,2,True);g.line(400,625,400,311,LINE,2,True)
        for x,y,c in [(240,394,BLUE),(540,400,TEAL),(420,553,PURPLE)]:
            for dx,dy in [(-45,11),(-24,-21),(25,-14),(44,15),(-8,34)]:g.circle(x+dx,y+dy,6,c)
            ellipse(g,x,y,38,26,c,15,True);cross(g,x,y,c)
        g.line(400,480,586,322,NAVY,3,True);g.text(592,317,'trait 1',20,NAVY,True,'end');g.line(400,480,166,532,NAVY,3,True);g.text(110,556,'trait 2',20,NAVY,True)
        g.text(87,646,'Dots: scores • +: centroid • dashed: region',19,MUTED,True)
    elif num in ('34','35'):
        # Show one block containing two whole plots. In the 3-stratum case subdivide B cells.
        g.rect(94,312,608,280,'#EDF4F4',TEAL,12,2);g.text(112,341,'One illustrative block',21,TEAL,True)
        for i,x in enumerate([111,407]):
            g.rect(x,355,278,216,WHITE,BLUE,9,2);g.text(x+12,383,f'Whole plot A{i+1}',21,BLUE,True)
            for j,y in enumerate([400,478]):
                g.rect(x+10,y,258,67,'#E6F0F4',LINE,4,1);g.text(x+20,y+28,f'B{j+1}',19,NAVY,True)
                if num=='35':
                    for k,xx in enumerate([x+75,x+168]):g.rect(xx,y+9,85,48,'#EEE7F5',PURPLE,4,1);g.text(xx+42,y+39,f'C{k+1}',17,PURPLE,True,'middle')
        g.para(86,618,'Randomization occurs at each nested level; replicate whole units, not individual response rows.',624,20,MUTED,False,25,limit=652)
    elif num=='36':
        for i,(name,ts) in enumerate([('Unit 1',[0,1,2,3]),('Unit 2',[0,1,2,3]),('Unit 3',[0,.7,2.8]),('Unit 4',[.3,1.6,3])]):
            y=345+i*70;g.text(87,y+7,name,22,NAVY,True);g.line(230,y,672,y,LINE,2)
            for t in ts:g.circle(240+t*136,y,9,BLUE if i<2 else TEAL)
        for t in range(4):g.text(240+t*136,635,f't{t}',19,MUTED,False,'middle')
        g.text(88,596,'Complete and irregular profiles',20,NAVY,True)


rows=[]
for line in (META/'infographic_content.txt').read_text().splitlines():
    p=line.split('|'); num,section,title,layout,vigs,functions,source=p[:7]; rest=p[7:]; assert len(rest) in (7,9),p
    nodes=list(zip(rest[:-1:2],rest[1:-1:2])); takeaway=rest[-1]; ac=ACCENTS[section]; ischart=layout in ('drc','coverage','leakage')
    g=SVG(f'{num}. {title}',takeaway+' '+ ' '.join(t+': '+b for t,b in nodes))
    g.rect(0,0,W,H,PAPER,r=0);g.rect(0,0,W,177,NAVY,r=0);g.rect(0,0,14,177,ac,r=0)
    g.text(65,44,section.upper(),20,'#D4E9F1',True);g.text(1375,44,f'canonDiscrim  /  {num} of 40',20,'#D4E9F1',True,'end')
    g.para(65,101,title,1310,40,WHITE,True,45,limit=163)
    if not ischart:g.text(66,211,'CONCEPTUAL DIAGRAM  •  '+('compare interpretations' if layout=='compare' else 'follow the scientific workflow' if layout=='flow' else 'organize the statistical relationships'),18,MUTED,True)
    cols=[ac,TEAL if ac!=TEAL else BLUE,PURPLE if ac!=PURPLE else OCHRE,OCHRE if ac!=OCHRE else BLUE]
    def c(i,x,y,w,h,tag=None):g.card(x,y,w,h,*nodes[i],cols[i],tag or f'0{i+1}')
    if num in {'02','03','13','17','24','29','30','34','35','36'}:
        schematic(g,num,nodes)
        layout='schematic'
    elif layout in ('flow','routes'):
        for i in range(3):c(i,66+i*444,268,420,329,'STEP '+str(i+1) if layout=='flow' else 'ROUTE '+str(i+1))
        if layout=='flow':
            for x in (486,930):g.line(x,429,x+23,429,MUTED,2,True)
    elif layout in ('fork','join','compare'):
        if layout=='fork':
            c(0,354,242,732,174,'COMMON QUESTION');c(1,66,463,632,197,'ROUTE A');c(2,742,463,632,197,'ROUTE B')
            g.line(720,416,720,440,MUTED,2);g.line(382,440,1058,440,MUTED,2);g.line(382,440,382,462,MUTED,2,True);g.line(1058,440,1058,462,MUTED,2,True)
        else:
            c(0,66,243,632,195,'A');c(1,742,243,632,195,'B');c(2,354,482,732,178,'INTERPRETATION' if layout=='compare' else 'COMBINE')
            g.line(382,438,382,459,MUTED,2);g.line(1058,438,1058,459,MUTED,2);g.line(382,459,1058,459,MUTED,2);g.line(720,459,720,481,MUTED,2,True)
    elif layout=='grid':
        for i in range(4):c(i,66+(i%2)*676,241+(i//2)*211,632,195,'COMPONENT '+str(i+1))
    elif layout=='drc':chart_drc(g,nodes)
    elif layout=='coverage':chart_coverage(g,nodes)
    elif layout=='leakage':chart_leakage(g,nodes)
    else:raise ValueError(layout)
    g.rect(66,690,1308,121,'#E7F0F3',r=10);g.text(88,719,'INTERPRETATION CHECK',18,NAVY,True);g.para(88,752,takeaway,1264,25,NAVY,False,31,limit=803)
    # All function identifiers retained in metadata, with a readable primary entry point on the page.
    primary=functions.split('; ')[0];g.text(66,845,'R entry point: '+primary+'()',19,NAVY,True)
    g.para(66,875,'Basis: '+source,1308,17,MUTED,False,21,limit=897)
    name=f'09C_{num}.svg';out=a.svg_dir/name;g.save(out);ET.parse(out)
    rows.append(dict(id=num,section=section,title=title,filename=name,layout=layout,kind='independent_reference_data' if ischart else 'conceptual',vignettes=vigs,functions=functions,basis=source,interpretation=takeaway))
assert [int(r['id']) for r in rows]==list(range(1,41))
with (a.svg_dir/'index.csv').open('w',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
if a.atlas:
    import cairosvg,fitz
    atlas=fitz.open();toc=[]
    for r in rows:
        pdf=cairosvg.svg2pdf(url=str(a.svg_dir/r['filename']));doc=fitz.open(stream=pdf,filetype='pdf');atlas.insert_pdf(doc);toc.append([1,r['id']+'. '+r['title'],len(atlas)])
    atlas.set_toc(toc);atlas.set_metadata({'title':'canonDiscrim: 40 scientific infographics','subject':'Conceptual diagrams and independently computed reference results; R runtime pending','author':'canonDiscrim documentation'});atlas.save(a.atlas,garbage=4,deflate=True);atlas.close()
print(json.dumps({'svg':len(rows),'data_panels':sum(r['kind']=='independent_reference_data' for r in rows),'conceptual':sum(r['kind']=='conceptual' for r in rows),'atlas':str(a.atlas) if a.atlas else None}))
