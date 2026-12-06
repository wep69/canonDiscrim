"""Independent numerical/graphics reference; does not call R or validate ggplot2 rendering."""
from pathlib import Path
import sys, json, csv
import numpy as np
from scipy.linalg import eigh
from scipy.stats import rankdata
from sklearn.datasets import load_iris
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap
from matplotlib.ticker import PercentFormatter, MaxNLocator
from itertools import permutations
out=Path(sys.argv[1] if len(sys.argv)>1 else 'reference_06ABC');out.mkdir(parents=True,exist_ok=True)
figdir=out/'figures';figdir.mkdir(exist_ok=True)
checks=[]
def ck(name,cond):
    checks.append({'check':name,'pass':bool(cond)})
    if not cond: raise AssertionError(name)
X,g=load_iris(return_X_y=True); names=['Sepal length','Sepal width','Petal length','Petal width']; p=X.shape[1]; groups=np.unique(g)
def fit(X,g):
    m=X.mean(0); E=np.zeros((p,p)); H=E.copy()
    for j in groups:
        y=X[g==j]; mu=y.mean(0); d=y-mu;E+=d.T@d;H+=len(y)*np.outer(mu-m,mu-m)
    T=(X-m).T@(X-m); r,A=eigh(H,E);r=r[::-1]; A=A[:,::-1][:,:2]*np.sqrt(len(X)-len(groups)); A*=np.sign(A[np.argmax(abs(A),axis=0),np.arange(2)])
    return H,E,T,r,A
H,E,T,r,A=fit(X,g)
def attribution(H,E,T,A):
    d=np.sum(A*(T@A),axis=0); parallel=A*(T@A)/d; total=np.abs(A)*np.sqrt(np.diag(T)[:,None]/d)
    def val(S):
        if not S:return 0.
        ix=np.ix_(S,S); roots=eigh(H[ix],E[ix],eigvals_only=True);return np.sum(roots/(1+roots))
    full=val(list(range(p))); phi=np.zeros(p)
    for order in permutations(range(p)):
        prev=[]; v=0.
        for j in order:
            prev.append(j); q=val(prev); phi[j]+=q-v;v=q
    phi/=24
    loss=full-np.array([val([j for j in range(p) if j!=i]) for i in range(p)])
    return parallel,total,phi,loss,full
D,Q,S,U,F=attribution(H,E,T,A)
ck('observed closure',np.allclose(T,H+E));ck('DRC signed conservation',np.allclose(D.sum(0),1));ck('DRC magnitude bounds',np.all(abs(D)<=Q+1e-12));ck('Shapley conservation',np.isclose(S.sum(),F));ck('deletion loss nonnegative',np.all(U>=-1e-12))
scale=lambda M,T: M/np.sqrt(np.outer(np.diag(T),np.diag(T)))
M=[scale(a,T) for a in [H,E,T]]
ck('common diagonal scale preserves closure',np.allclose(M[0]+M[1],M[2]));ck('total diagonal equals one',np.allclose(np.diag(M[2]),1));ck('matrix symmetry',all(np.allclose(a,a.T) for a in M))
f=np.diag([.1,100,2,5]);ck('unit invariance of common scale',np.allclose(scale(f@H@f,f@T@f),M[0]));ck('raw units are not invariant',not np.allclose(H,f@H@f))
# Term example: adjusted hypothesis, full-model error and total are not interchangeable.
G=np.column_stack([np.ones(len(g)),g==1,g==2,X[:,2]]);Y=X[:,:2];coef=np.linalg.lstsq(G,Y,rcond=None)[0];res=Y-G@coef;Et=res.T@res;Tt=(Y-Y.mean(0)).T@(Y-Y.mean(0)); Hm=(G@coef-Y.mean(0)).T@(G@coef-Y.mean(0));L=np.eye(4)[1:3];LB=L@coef;Ht=LB.T@np.linalg.solve(L@np.linalg.solve(G.T@G,L.T),LB)
ck('term global closure',np.allclose(Tt,Hm+Et));ck('selected term not full model',not np.allclose(Tt,Ht+Et));ck('term effect total closure',np.allclose(scale(Ht+Et,Tt),scale(Ht,Tt)+scale(Et,Tt)))
# Refit-based DRCs; isolated roots are matched in a fixed residual metric.
L=np.linalg.cholesky(E).T; unit=lambda V: V/np.linalg.norm(V,axis=0); A0=unit(L@A)
rng=np.random.default_rng(2026); B=499; boot=np.full((B,p,2),np.nan); lossdraw=np.full((B,p),np.nan); shapdraw=lossdraw.copy()
for i in range(B):
    ix=np.concatenate([rng.choice(np.flatnonzero(g==j),sum(g==j),replace=True) for j in groups]);h,e,t,z,a=fit(X[ix],g[ix]);d,q,s,u,full=attribution(h,e,t,a);lossdraw[i]=u;shapdraw[i]=s
    C=np.abs(A0.T@unit(L@a));best=C.argmax(1);inv=C.argmax(0)
    for k,j in enumerate(best):
        other=max(C[k,1-j],C[1-k,j]); distinct=(r[0]-r[1])/r[0]>.05 and (z[0]-z[1])/z[0]>.05
        if distinct and inv[j]==k and C[k,j]>=.7 and C[k,j]-other>=.05: boot[i,:,k]=d[:,j]
ck('bootstrap count',len(boot)==B);ok=np.isfinite(boot).all(1);ck('valid DRC draws sum to one',np.allclose(np.nansum(boot,axis=1)[ok],1));ck('at least 100 valid per axis',np.min(ok.sum(0))>=100)
lo,hi=np.nanquantile(boot,[.025,.975],axis=0);ck('ordered endpoints',np.all(lo<=hi));ck('negative estimates preserved',np.any(D<0))
rankmat=np.column_stack([rankdata(-D[:,0],method='min'),rankdata(-Q[:,0],method='min'),rankdata(-S,method='min'),rankdata(-U,method='min')]);ck('native rank bounds',np.all((rankmat>=1)&(rankmat<=p)))
rr=np.array([rankdata(-v,method='min') for v in lossdraw]);top=(rr<=2).mean(0);ck('top-k probabilities bounded',np.all((top>=0)&(top<=1)));ck('top2 probability sum without ties',np.isclose(top.sum(),2))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','svg.fonttype':'none','figure.facecolor':'white','savefig.facecolor':'white'})
blue='#17678B';orange='#B34D22';cm=LinearSegmentedColormap.from_list('div',[orange,'#f7f7f7',blue]);seq=LinearSegmentedColormap.from_list('rank',['#8BC6DC','#F3F4F5'])
def save(fig,name):
    for ext in ['svg','png']:fig.savefig(figdir/f'{name}.{ext}',dpi=300,bbox_inches='tight')
    plt.close(fig)
def pointaxis(ax,x,title,xlabel):
    y=np.arange(p);ax.axvline(0,color='.65',lw=.8);ax.scatter(x,y,c=blue,s=42,zorder=3);ax.set_yticks(y,names);ax.invert_yaxis();ax.set_title(title,loc='left',fontsize=11);ax.set_xlabel(xlabel);ax.grid(axis='x',alpha=.18)
fig,axs=plt.subplots(1,2,figsize=(9.8,3.2),layout='constrained');pointaxis(axs[0],D[:,0],'A   Parallel DRC | Can 1','Signed fraction');pointaxis(axs[1],Q[:,0],'B   Total DRC | Can 1','Dimensionless magnitude');fig.suptitle('Iris • complementary DRC estimands (point estimates)',fontsize=13,fontweight='bold');save(fig,'01_point_drc')
fig,ax=plt.subplots(figsize=(7.3,3.5),layout='constrained');im=ax.imshow(rankmat,cmap=seq,vmin=1,vmax=4,aspect='auto');ax.set_yticks(range(p),names);ax.set_xticks(range(4),['Parallel DRC\nCan 1','Total DRC\nCan 1','Shapley\nPillai','Deletion loss\nPillai']);
for i in range(p):
    for j in range(4):ax.text(j,i,str(int(rankmat[i,j])),ha='center',va='center',color='#16212A')
ax.set_title('Iris • native ranks by estimand (1 = highest)');ax.tick_params(length=0);save(fig,'02_rank_heatmap')
fig,axs=plt.subplots(1,2,figsize=(9.8,3.3),layout='constrained');
for k,ax in enumerate(axs):
    y=np.arange(p);ax.axvline(0,color='.65',lw=.8);ax.hlines(y,lo[:,k],hi[:,k],color=blue,lw=1.5);ax.scatter(D[:,k],y,color=blue,s=40,zorder=3);ax.set_yticks(y,names);ax.invert_yaxis();ax.set_title(f'Can {k+1} | {ok[:,k].sum()}/{B} accepted',loc='left',fontsize=11);ax.set_xlabel('Parallel DRC (signed fraction)');ax.grid(axis='x',alpha=.18)
fig.suptitle('Iris • point estimates and pointwise 95% percentile intervals',fontsize=13,fontweight='bold');save(fig,'03_bootstrap_forest')
fig,ax=plt.subplots(figsize=(7,3.6),layout='constrained');ax.boxplot([boot[np.isfinite(boot[:,i,0]),i,0] for i in range(p)],vert=False,positions=np.arange(p),patch_artist=True,boxprops={'facecolor':'#DCEBF0','edgecolor':blue},medianprops={'color':blue},flierprops={'markersize':2,'alpha':.35});ax.scatter(D[:,0],np.arange(p),color=orange,zorder=4,label='Reference estimate');ax.set_yticks(range(p),names);ax.invert_yaxis();ax.axvline(0,color='.65',lw=.8);ax.set_xlabel('Parallel DRC (signed fraction)');ax.set_title(f'Iris • bootstrap distribution | Can 1 ({ok[:,0].sum()}/{B})');ax.legend(frameon=False,loc='lower right');save(fig,'04_bootstrap_distribution')
fig,ax=plt.subplots(figsize=(6.8,3.3),layout='constrained');pointaxis(ax,top,'Iris • Pillai deletion loss | Top-2 frequency','Fraction of complete bootstrap draws');ax.set_xlim(0,1);ax.xaxis.set_major_formatter(PercentFormatter(1));save(fig,'05_top2_frequency')
fig,axs=plt.subplots(1,3,figsize=(11.5,4.3),layout='constrained');bound=max(np.max(abs(a)) for a in M)
for ax,a,n in zip(axs,M,['H | hypothesis','E | error','T | total']):
    im=ax.imshow(a,cmap=cm,norm=TwoSlopeNorm(vmin=-bound,vcenter=0,vmax=bound));ax.set_xticks(range(p),names,rotation=55,ha='right',fontsize=8);ax.set_yticks(range(p),names,fontsize=8);ax.set_title(n,fontsize=11);ax.tick_params(length=0)
    for i in range(p):
        for j in range(p):ax.text(j,i,f'{a[i,j]:.2f}',ha='center',va='center',fontsize=9,color='white' if abs(a[i,j])>.65*bound else '#16212A')
fig.colorbar(im,ax=axs,location='bottom',shrink=.65,label='SSCP scaled by common observed total diagonal');fig.suptitle('Iris • observed scatter matrices on a common scale',fontsize=13,fontweight='bold');save(fig,'06_HE_T_heatmap')
with (out/'iris_graphics_reference.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['variable','dimension','parallel_drc','total_drc','lower95','upper95','R_valid','R_requested','shapley_pillai','pillai_loss','prob_top2_loss']);
    for i in range(p):
        for k in range(2):w.writerow([names[i],k+1,D[i,k],Q[i,k],lo[i,k],hi[i,k],ok[:,k].sum(),B,S[i],U[i],top[i]])
with (out/'iris_matrix_reference.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['matrix','row','column','raw_sscp','common_scaled']);
    for n,a,b in zip(['H','E','T'],[H,E,T],M):
        for i in range(p):
            for j in range(p):w.writerow([n,names[i],names[j],a[i,j],b[i,j]])
ck('six SVG files generated',len(list(figdir.glob('*.svg')))==6);ck('six PNG files generated',len(list(figdir.glob('*.png')))==6)
(out/'reference_results.json').write_text(json.dumps({'scope':'Independent Python calculation and rendered reference graphics; no R execution or coverage certification','passed':sum(x['pass'] for x in checks),'total':len(checks),'checks':checks},indent=2)+'\n');print(f'{len(checks)}/{len(checks)} independent checks passed')
