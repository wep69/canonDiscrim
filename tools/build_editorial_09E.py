"""Generate a source-based (not Rd2pdf) reference companion and eight cheatsheets.
Dependencies: Python, reportlab, DejaVu fonts. No R execution.
"""
from pathlib import Path
import argparse,csv,re,html,textwrap,json
from reportlab.lib.pagesizes import A4
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,Preformatted,PageBreak,KeepTogether,Table,TableStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
ap=argparse.ArgumentParser();ap.add_argument('--out',required=True,type=Path);ap.add_argument('--font-dir',type=Path,default=Path('/usr/share/fonts/truetype/dejavu'));a=ap.parse_args();O=a.out;O.mkdir(parents=True,exist_ok=True);P=Path(__file__).resolve().parents[1];VER=re.search(r'^Version: (.*)$',(P/'DESCRIPTION').read_text(),re.M).group(1)
for k,n in [('Body','DejaVuSans.ttf'),('Bold','DejaVuSans-Bold.ttf'),('Mono','DejaVuSansMono.ttf')]:pdfmetrics.registerFont(TTFont(k,str(a.font_dir/n)))
NAVY='#18354A';TEAL='#146A70';INK='#23333F';GRAY='#5A6874';PALE='#F0F5F7'
styles={
 'title':ParagraphStyle('title',fontName='Bold',fontSize=23,leading=29,textColor=colors.HexColor(NAVY),spaceAfter=12),
 'h1':ParagraphStyle('h1',fontName='Bold',fontSize=16,leading=21,textColor=colors.HexColor(NAVY),spaceAfter=7,keepWithNext=True),
 'h2':ParagraphStyle('h2',fontName='Bold',fontSize=11.5,leading=15,textColor=colors.HexColor(TEAL),spaceBefore=8,spaceAfter=5,keepWithNext=True),
 'body':ParagraphStyle('body',fontName='Body',fontSize=9.1,leading=13.2,textColor=colors.HexColor(INK),spaceAfter=6,splitLongWords=True),
 'note':ParagraphStyle('note',fontName='Body',fontSize=8.3,leading=12,textColor=colors.HexColor(GRAY),spaceAfter=8),
 'code':ParagraphStyle('code',fontName='Mono',fontSize=8.1,leading=11.2,textColor=colors.HexColor(NAVY),backColor=colors.HexColor(PALE),borderPadding=5,spaceAfter=8),
}
def para(s,style='body'):return Paragraph(html.escape(str(s)).replace('\n','<br/>'),styles[style])
def code(s):
 lines=[]
 for l in s.splitlines():lines+=textwrap.wrap(l,width=int(507/(styles['code'].fontSize*.61))-3,subsequent_indent='    ',replace_whitespace=False,drop_whitespace=False,break_long_words=True,break_on_hyphens=False) or ['']
 return Preformatted('\n'.join(lines),styles['code'])
def header(c,d):
 w,h=A4;c.setStrokeColor(colors.HexColor('#C5D5DD'));c.line(39,h-30,w-39,h-30);c.setFont('Body',8);c.setFillColor(colors.HexColor(GRAY));c.drawString(39,h-22,'canonDiscrim  |  '+VER);c.drawRightString(w-39,h-22,d.title);c.line(39,32,w-39,32);c.drawString(39,20,'Source-based reading edition  |  R examples not executed');c.drawRightString(w-39,20,str(d.page))
class Doc(SimpleDocTemplate):
 def afterFlowable(self,flowable):
  if hasattr(flowable,'bookmark'):
   self.canv.bookmarkPage(flowable.bookmark);self.canv.addOutlineEntry(flowable.getPlainText(),flowable.bookmark,0,False)
def pdf(name,title,story):
 d=Doc(str(O/name),pagesize=A4,leftMargin=42,rightMargin=42,topMargin=46,bottomMargin=45,title=title,author='canonDiscrim documentation');d.build(story,onFirstPage=header,onLaterPages=header)
def take(s,k):
 m=re.search(r'(?m)^\\'+re.escape(k)+r'\{',s)
 if not m:return ''
 i=m.end();start=i;d=1
 while i<len(s):
  if s[i]=='\\' and i+1<len(s) and s[i+1] in '{}%\\':i+=2;continue
  if s[i]=='{':d+=1
  if s[i]=='}':
   d-=1
   if not d:return s[start:i].strip('\n')
  i+=1
 raise ValueError(k)
def clean(s):
 # Only simple inline wrappers; unrecognized Rd constructs retained literally.
 s=re.sub(r'\\(code|emph|strong|bold|samp|file|pkg|link|url|doi)\{([^{}]*)\}',lambda m:('https://doi.org/' if m[1]=='doi' else '')+m[2],s)
 return s.replace('\\%','%').replace('\\{','{').replace('\\}','}').replace('\\_','_')
def secthtml(k,s):return '<h3>'+html.escape(k)+'</h3>'+('<pre>'+html.escape(s)+'</pre>' if k in ('Usage','Examples (Rd source)','Additional Rd sections','Arguments (Rd source)') else '<p>'+html.escape(s).replace('\n','<br>')+'</p>')
css='''body{font-family:system-ui,sans-serif;color:#23333f;max-width:1000px;margin:auto;padding:24px;line-height:1.6}h1,h2{color:#18354a;line-height:1.25}h3{color:#146a70;margin-bottom:4px}pre{background:#f0f5f7;padding:12px;white-space:pre-wrap;overflow-wrap:anywhere;border-left:3px solid #146a70;font-size:13px}article{border-top:1px solid #c5d5dd;padding:18px 0}a{color:#146a70}nav{columns:2;column-gap:24px}nav a{display:block;overflow-wrap:anywhere}aside{background:#f0f5f7;padding:12px}input{font:inherit;width:95%;padding:8px}small{color:#5a6874}@media(max-width:600px){nav{columns:1}}@media print{article{break-before:page}nav{columns:3}}'''
def page(title,body):return '<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>'+html.escape(title)+'</title><style>'+css+'</style><body>'+body+'</body></html>'
reg=list(csv.DictReader((P/'inst/metadata/contracts/api_registry.csv').open()));names={r['function'] for r in reg};by={n:p for p in (P/'man').glob('*.Rd') for n in re.findall(r'\\alias\{([^}]+)\}',p.read_text())};topics=sorted({by[n] for n in names});assert len(topics)==103
intro='All 104 exported functions, 103 public help topics and 313 documented cases. This is a source-based reference companion, not the official R-generated manual. Usage, arguments, examples and scientific cautions are drawn from the Rd source. Rd control tags in examples indicate conditional execution. No example output is claimed. Use help() and the official R CMD Rd2pdf build after local validation.'
story=[para('canonDiscrim', 'title'),para('Reference companion | 09E','h1'),para(intro),para('Version '+VER,'note'),para('Alphabetical topic index','h2')]
nav=[];articles=[];index_labels=[]
for p in topics:
 s=p.read_text();title=take(s,'title');aliases=[n for n in re.findall(r'\\alias\{([^}]+)\}',s) if n in names];nav.append('<a href="#'+p.stem+'">'+html.escape(' / '.join(aliases))+'</a>');index_labels.append(' / '.join(aliases))
index_rows=[index_labels[i:i+3] for i in range(0,len(index_labels),3)]
for row in index_rows:row.extend(['']*(3-len(row)))
idx=Table([[para(t,'note') for t in row] for row in index_rows],colWidths=[170,170,170]);idx.setStyle(TableStyle([('VALIGN',(0,0),(-1,-1),'TOP'),('TOPPADDING',(0,0),(-1,-1),0),('BOTTOMPADDING',(0,0),(-1,-1),0),('LEFTPADDING',(0,0),(-1,-1),2),('RIGHTPADDING',(0,0),(-1,-1),2),('ROWBACKGROUNDS',(0,0),(-1,-1),[colors.white,colors.HexColor(PALE)])]));story.append(idx)
for p in topics:
 s=p.read_text();title=clean(take(s,'title'));aliases=[n for n in re.findall(r'\\alias\{([^}]+)\}',s) if n in names];h=para(' / '.join(aliases),'h1');h.bookmark=p.stem;story+=[PageBreak(),h,para(title,'body')];blocks=[f'<article id="{p.stem}"><h2>{html.escape(" / ".join(aliases))}</h2><p>{html.escape(title)}</p>']
 for tag,label in [('description','Description'),('usage','Usage'),('arguments','Arguments'),('details','Details'),('value','Return value'),('references','References'),('seealso','See also'),('note','Note'),('examples','Examples (Rd source)')]:
  v=take(s,tag)
  if not v:continue
  if tag!='examples':v=clean(v)
  if tag=='arguments':
   v=re.sub(r'\\item\{([^{}]+)\}\{(.*?)\}(?=\s*(?:\\item\{|$))',lambda m:m[1]+': '+m[2].strip()+'\n',v,flags=re.S).strip()
  story.append(para(label,'h2'));story.append(code(v) if tag in ('usage','examples') else para(v));blocks.append(secthtml(label,v))
 # Exact original full source in HTML; if nonstandard sections remain, source is available.
 blocks.append('<details><summary>Exact Rd source</summary><pre>'+html.escape(s)+'</pre></details></article>');articles.append(''.join(blocks))
pdf('canonDiscrim_reference_companion.pdf','Reference companion',story)
body='<h1>canonDiscrim | Reference companion</h1><p>'+html.escape(intro)+'</p><input id="filter" placeholder="Filter functions" aria-label="Filter functions"><nav id="nav">'+''.join(nav)+'</nav>'+''.join(articles)+'''<script>const q=document.getElementById('filter');q.addEventListener('input',()=>{const s=q.value.toLowerCase();document.querySelectorAll('nav a, article').forEach(x=>{const k=x.tagName==='ARTICLE'?x.querySelector('h2').textContent:x.textContent;x.hidden=!k.toLowerCase().includes(s)})});</script>'''
(O/'canonDiscrim_reference_companion.html').write_text(page('Reference companion',body))
# Concise workflows. These snippets are illustrative, not executed.
S=[
('01 | Fit, inspect, interpret', 'Begin with one independent row per experimental unit and complete, named responses.',[
('Classical geometry','library(canonDiscrim)\nX <- iris[,1:4]; g <- iris$Species\nf <- cda(y=X, group=g, method="classical")\ncda_dimensions(f)\ncda_sscp(f)\ncda_diagnose(f)','H describes selected separation; E describes residual scatter. For a term, H + E is not necessarily global T.'),
('Ridge sensitivity','r <- cda(y=X,group=g,method="ridge",lambda=.2)\ncda_regularization(r)\ncda_dimensions(r)','Inspect observed and fitted geometry separately. Do not attach classical p-values to regularized directions.'),
('Interpretation','cda_scores(f)\ncda_centroids(f)\ncda_coefficients(f)\ncda_structure_table(f)','Axis signs are arbitrary; near-tied roots may identify a subspace more reliably than individual axes.')]),
('02 | Variable contributions', 'Define the estimand before comparing traits; avoid a pooled rank of unlike methods.',[
('Classical and structural measures','f <- cda(y=iris[,1:4],group=iris$Species)\na <- cda_importance(f,c("coefficients","structure","potency","drc"))\ncda_importance_compare(a)\ncda_drc(f)','Parallel DRC is signed and additive within a specified direction; total DRC is a length ratio and not additive.'),
('Joint contributions and loss','cda_drc_subset(f,c("Petal.Length","Petal.Width"))\ncda_importance(f,c("loss","shapley","dominance","commonality"))\ncda_subspace_importance(f)','Fixed H/E subset games are not refitted predictive importance. Shared commonality overlaps across traits; projector leverage is not separation partition.'),
('Suppression and visual agreement','cda_suppression(f)\ncda_importance_agreement(cda_importance(f,c("shapley","dominance")))\ncda_plot_importance(cda_importance(f,"drc"),"rank_heatmap",columns=1:4)','Flags are exploratory, not formal suppression tests. Report method, metric, unit and dimension.')]),
('03 | Bootstrap and ranking', 'Use the experimental sampling unit, keep all failures and match axes to the reference.',[
('Common resampling plan','f <- cda(y=iris[,1:4],group=iris$Species)\nb <- cda_bootstrap(f,R=999,seed=14)\na <- cda_bootstrap_importance(b,c("drc","loss"))','Default is stratified independent-row resampling. Cluster and complex designs require their own valid routes.'),
('Pointwise intervals','cda_bootstrap_intervals(a,level=.95,method="percentile")\ncda_plot_bootstrap_importance(a,columns=1:4)','Report requested and valid counts, rejected axes and interval status. Coverage is not certified; a pilot found 87% and 89% at nominal 95%.'),
('Ranks and regions','cda_rank_stability(a,top_k=2)\ncc <- cda_bootstrap_centroids(b,coordinates="fixed")\nrr <- cda_centroid_regions(cc)\ncda_plot_triplot(cda_score_geometry(f,regions=rr))','Fixed and refitted coordinates answer different questions. Rank frequencies are descriptive, not rank confidence intervals or FDR control.')]),
('04 | Graphics and export', 'Show observed and fitted geometry with explicit scales and genuine dimensions.',[
('H, E and T','f <- cda(y=iris[,1:4],group=iris$Species)\ncda_matrix_plot(f,annotate=TRUE)\nh <- cda_he_geometry(f,space="canonical")\ncda_plot_he(h)','Native HE plots are effect-size displays. Intersection is not a significance test.'),
('Triplot and 3D response coordinates','p <- cda_plot_triplot(cda_score_geometry(f))\nif (requireNamespace("plotly",quietly=TRUE)) {\n  cda_plot_he3d(cda_he_geometry(f,dims=1:3,space="response"))\n}','Iris has only two canonical axes; response-space 3D is not canonical 3D. Structural vector scales differ from score scales.'),
('Publication output','cda_export_figure(p,tempfile(fileext=".pdf"))\nif(capabilities("cairo"))\n  cda_export_figure(p,tempfile(fileext=".svg"))','Static exports require compatible devices; Plotly HTML needs htmlwidgets and Pandoc. Do not overwrite previous files.')]),
('05 | Agricultural fixed effects', 'Use explicit treatment factors, blocks and unit identifiers; distinguish cells and marginal means.',[
('Simulated factorial RCBD','set.seed(41)\nd <- expand.grid(N=c("low","high"),P=c("low","high"),block=1:8)\nd$height <- 10+2*(d$N=="high")+rnorm(nrow(d))\nd$yield <- 5+3*(d$P=="high")+rnorm(nrow(d))\na <- cda_agri_design(d,c("height","yield"),c("N","P"),\n                     "RCBD",block="block")','Simulated data only. RCBD requires complete blocks. Unit-level independence must follow the actual randomization.'),
('Effect-specific geometry and means','f <- cda_agri_term(a,"N",type="III")\ncda_importance(f,"drc")\ncda_agri_means(a,fit=f,by="N")','Type II and III hypotheses differ in unbalanced designs. Projected means treat fitted directions as fixed.'),
('Summary and planned contrasts','cda_agri_summary(a,inference="classical",adjust="holm")\n?cda_agri_contrast\n?cda_agri_trend','Specify meaningful contrasts and real dose values. Holm adjustment uses the declared family only when all p-values exist.')]),
('06 | Multiple error strata', 'Whole plots, subplots and repeated profiles must not be resampled as unrelated rows.',[
('Simulated balanced split plot','set.seed(707)\nd <- expand.grid(A=letters[1:3],B=1:3,block=1:8)\nd$unit <- interaction(d$block,d$A,drop=TRUE)\nd$y <- as.integer(factor(d$A))+d$B+rnorm(nrow(d))\nd$v <- as.integer(factor(d$A))*d$B+rnorm(nrow(d))\ns <- cda_agri_splitplot(d,c("y","v"),"A","B","unit","block")','A uses whole-plot error; B and A:B use subplot error. Three-level design uses cda_agri_splitsplit().'),
('Inference and attribution','cda_agri_stratum_test(s,"A",method="classical")\nf <- cda_agri_stratum_cda(s,"A")\ncda_importance(f,"drc")','Randomization requires the actual assignment mechanism. Nonseparable covariance uses Wald and refitted null inference, not classical MANOVA.'),
('Complex bootstrap','b <- cda_agri_bootstrap(s,"A",B=999,seed=7,\n                       resample_blocks=TRUE)\ncda_agri_bootstrap_importance(b,methods="drc")','Only confirm sampled-block bootstrap if blocks are independent sampled units. See temporal, mixed and covariance manuals; coverage and convergence require auditing.')]),
('07 | High dimension and prediction', 'Prediction-only objects are distinct from native canonical geometry.',[
('Low-rank ridge','set.seed(3); z <- matrix(rnorm(30*120),30,120)\ng <- rep(1:3,each=10)\nh <- cda_highdim(z,g,lambda=.2,n_dims=2)\nh$diagnostics','Screening is marginal supervision, not joint sparse optimization. Never screen before splitting data.'),
('Fit and predict','X <- iris[,1:4]; g <- iris$Species\ntrain <- c(1:40,51:90,101:140)\nf <- cda_predictive_fit(X[train,],g[train],method="qda")\ncda_predictive_predict(f,X[-train,])','Ridge, QDA, sparse/resistant centroids and kernel density models are classifiers; class posterior calibration is not guaranteed.'),
('Nested validation','g <- list(list(method="ridge",lambda=.1),\n          list(method="qda",lambda=.2),list(method="kernel"))\ncda_nested_validate(iris[,1:4],iris$Species,g,outer=5,inner=3)','All preprocessing and tuning occur inside training folds. Grouped units must remain intact; temporal/spatial splits are pending.')]),
('08 | Audit, report and validation', 'Keep results, provenance, diagnostics and pending validation separate.',[
('Self-contained report','f <- cda(y=iris[,1:4],group=iris$Species)\ncda_report_bundle(f,tempfile(),methods=c("drc","loss"))','Report includes full CSVs, session information and section status. Raw data are not exported by default.'),
('Shiny and help','?cda_importance\n?cda_agri_covariance\nif(requireNamespace("shiny",quietly=TRUE) &&\n   requireNamespace("plotly",quietly=TRUE)) {\n  app <- cda_workbench(run=FALSE)\n}','Launch only when desired; browser execution and export devices remain unvalidated in this checkpoint.'),
('Local reproducibility','sessionInfo()\npackageVersion("canonDiscrim")\ncda_capabilities()','Run the Windows validation protocol, all examples, testthat, vignette rendering and R CMD check. Use the shared bibliography; replace placeholder maintainer metadata with verified information before publication.')])]
styles['body'].fontSize=11.5;styles['body'].leading=16;styles['body'].spaceAfter=11
styles['note'].fontSize=10.2;styles['note'].leading=14;styles['note'].spaceAfter=11
styles['code'].fontSize=10;styles['code'].leading=14;styles['code'].spaceAfter=10
styles['h2'].fontSize=13.2;styles['h2'].leading=17;styles['h2'].spaceBefore=13
ss=[para('canonDiscrim | Quick reference','title'),para('Eight workflow cheatsheets. English reading edition, '+VER+'. Code snippets are source-reviewed, not executed. All simulated examples are educational.','note')];hbody=['<h1>canonDiscrim | Quick reference</h1><aside>Eight workflows. Source-reviewed code; R not executed. Version '+VER+'.</aside>']
for i,(title,lead,panels) in enumerate(S):
 if i:ss.append(PageBreak())
 h=para(title,'h1');h.bookmark='sheet'+str(i+1);ss+=[h,para(lead,'note')];hbody.append('<article id="sheet'+str(i+1)+'"><h2>'+html.escape(title)+'</h2><p>'+html.escape(lead)+'</p>')
 for label,ex,note in panels:
  ss.append(KeepTogether([para(label,'h2'),code(ex),para(note)]));hbody.append('<h3>'+html.escape(label)+'</h3><pre>'+html.escape(ex)+'</pre><p>'+html.escape(note)+'</p>')
 hbody.append('</article>')
pdf('canonDiscrim_cheatsheets.pdf','Quick reference',ss);(O/'canonDiscrim_cheatsheets.html').write_text(page('Quick reference',''.join(hbody)))
(O/'cheatsheet_content.json').write_text(json.dumps(S,indent=2,ensure_ascii=False));print('103 public topics; 8 workflow sheets generated')
