"""Independent numerical reference; does not execute R. Run with output directory."""
from pathlib import Path
import sys, json, csv
import numpy as np
from scipy.linalg import eigh
from scipy.stats import rankdata, spearmanr, kendalltau
from sklearn.datasets import load_iris
out=Path(sys.argv[1] if len(sys.argv)>1 else 'reference_05EFG');out.mkdir(parents=True,exist_ok=True)
checks=[]
def check(name,condition):
    checks.append({'check':name,'pass':bool(condition)})
    if not condition: raise AssertionError(name)
def ranks(v): return rankdata(-v,method='min')
def cumulative(v,target):
    if not np.isfinite(v).all() or np.any(v < -1e-8*np.max(np.abs(v))) or v.sum()<=0:return np.full(len(v),np.nan)
    v=np.maximum(v,0); order=np.argsort(-v); idx=np.flatnonzero(np.cumsum(v[order])/v.sum()>=target-1e-12)[0];return (v>=v[order[idx]])&(v>0)
V=np.array([[.5,.3,.2],[.4,.4,.2],[.1,.6,.3],[np.nan,.7,.3]])
good=np.isfinite(V).all(1); R=np.array([ranks(v) for v in V[good]])
check('complete block count',good.sum()==3);check('inclusive tie rank',np.array_equal(R[1],[1,1,3]));check('top1 frequencies',np.allclose((R<=1).mean(0),[2/3,2/3,0]));check('topk ties allow more than k',np.sum(R[1]<=1)==2)
check('rank medians',np.array_equal(np.median(R,axis=0),[1,1,3]));check('threshold sample fraction',good.mean()==.75);check('cumulative ties',np.array_equal(cumulative(V[1],.4),[1,1,0]));check('cumulative negative invalid',np.isnan(cumulative(np.array([-.2,.8,.4]),.8)).all());check('cumulative full target ignores zero',np.array_equal(cumulative(np.array([.6,.4,0]),1),[1,1,0]));check('cumulative rescaling invariant',np.array_equal(cumulative(V[0],.7),cumulative(10*V[0],.7)))
B=np.array([[1,2,3],[1,2,3],[3,2,1]])
check('paired spearman identity',np.isclose(spearmanr(R[0],B[0]).statistic,1));check('paired Kendall identity',np.isclose(kendalltau(R[0],B[0]).statistic,1));check('paired ties finite',np.isfinite(kendalltau(R[1],B[1]).statistic))
rng=np.random.default_rng(2026)
def shape_region(draws,center,level=.95,radial=False):
    good=np.isfinite(draws).all(1); D=draws[good]-center; M=np.eye(D.shape[1]) if radial else np.cov(D,rowvar=False); M=np.atleast_2d(M)
    eig,U=eigh(M)
    if eig[0]<=1e-10*eig[-1]:return None
    dist=np.sqrt(((D@U)**2/eig).sum(1));q=np.sort(dist)[int(np.ceil(level*len(dist)))-1];return q*q*M, q, np.mean(dist<=q),len(D), U@np.diag(np.sqrt(eig))
for d in (2,3):
    C=np.arange(1,d+1); Z=rng.normal(size=(499,d))@np.diag(np.arange(1,d+1))+C
    M,q,coverage,n,B=shape_region(Z,C)
    unit=rng.normal(size=(100,d));unit/=np.linalg.norm(unit,axis=1)[:,None];path=q*unit@B.T
    check(f'{d}D boundary',np.allclose(np.einsum('ij,jk,ik->i',path,np.linalg.inv(M),path),1));check(f'{d}D empirical inclusion',coverage>=.95);check(f'{d}D sample count',n==499)
    singular=Z.copy();singular[:,-1]=singular[:,0];check(f'{d}D singular refused',shape_region(singular,C) is None);check(f'{d}D radial available',shape_region(singular,C,radial=True) is not None)
    Z[:10,0]=np.nan; check(f'{d}D incomplete vectors dropped',shape_region(Z,C)[3]==489)
# Iris: independent eigenproblem, bootstrap counts, deletion loss, ranks and centroid geometry.
X,g=load_iris(return_X_y=True);groups=np.unique(g);names=['Sepal.Length','Sepal.Width','Petal.Length','Petal.Width']
def fit(X,g,w):
    m=np.average(X,axis=0,weights=w);H=np.zeros((4,4));E=H.copy();mus=[]
    for j in groups:
        ix=g==j; Y=X[ix]; wt=w[ix];mu=np.average(Y,axis=0,weights=wt);mus.append(mu);D=Y-mu;E+=D.T@(D*wt[:,None]);H+=wt.sum()*np.outer(mu-m,mu-m)
    r,a=eigh(H,E);a=a[:,-2:][:,::-1]*np.sqrt(w.sum()-len(groups));a*=np.sign(a[np.argmax(abs(a),axis=0),np.arange(2)]);return H,E,a,m,np.asarray(mus)
def value(H,E,ix):
    r=eigh(H[np.ix_(ix,ix)],E[np.ix_(ix,ix)],eigvals_only=True);return np.sum(r/(1+r))
def loss(H,E):return value(H,E,list(range(4)))-np.array([value(H,E,[i for i in range(4) if i!=j]) for j in range(4)])
H,E,A,m,mus=fit(X,g,np.ones(len(g)));C=(mus-m)@A;V0=loss(H,E);R0=ranks(V0);nboot=499; rankdraw=[];cent=[];sel=[]
for b in range(nboot):
    w=np.zeros(len(g),int)
    for j in groups:
        ix=np.flatnonzero(g==j);w[ix]=rng.multinomial(len(ix),np.repeat(1/len(ix),len(ix)))
    Xp=(X-m)@A; M=np.array([np.average(Xp[g==j],axis=0,weights=w[g==j]) for j in groups]);cent.append(M)
    if b==0:
        Y=np.repeat(Xp,w,axis=0);G=np.repeat(g,w);check('count centroid equals expanded rows',np.allclose(M,np.array([Y[G==j].mean(0) for j in groups])))
    Hb,Eb,Ab,mb,mub=fit(X,g,w);v=loss(Hb,Eb);r=ranks(v);rankdraw.append(r);sel.append(r<=2)
rankdraw=np.array(rankdraw);cent=np.array(cent);sel=np.array(sel)
check('Iris complete ranks',np.isfinite(rankdraw).all());check('Iris untied top2 sum',np.all(sel.sum(1)==2));check('Iris point loss nonnegative',np.all(V0>=0));check('Iris reference centroid weighted overall zero',np.allclose(C.mean(0),0,atol=1e-12))
with (out/'iris_rank_reference.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['variable','method','point_estimate','point_rank','R','prob_top2','median_rank','rank_q025','rank_q975'])
    for i,n in enumerate(names):w.writerow([n,'pillai_loss',V0[i],R0[i],nboot,sel[:,i].mean(),np.median(rankdraw[:,i]),np.quantile(rankdraw[:,i],.025,method='inverted_cdf'),np.quantile(rankdraw[:,i],.975,method='inverted_cdf')])
with (out/'iris_centroid_regions_reference.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['group','coordinates','R','center1','center2','shape11','shape12','shape22','standardized_radius','empirical_inclusion'])
    for j,grp in enumerate(groups):
        M,q,c,n,_=shape_region(cent[:,j,:],C[j]);check(f'Iris group {grp} empirical inclusion',c>=.95);check(f'Iris group {grp} positive shape',min(eigh(M,eigvals_only=True))>0);w.writerow([grp,'fixed',n,*C[j],M[0,0],M[0,1],M[1,1],q,c])
# Invariance of the legacy RMS under positive change of units.
scale=np.sqrt(np.diag(E/(len(g)-len(groups))));factor=np.array([10.,.01,7.,3.]);check('standardized RMS unit invariance',np.allclose(scale*np.sqrt(np.mean(A*A,axis=1)),scale*factor*np.sqrt(np.mean((A/factor[:,None])**2,axis=1))))
(out/'reference_results.json').write_text(json.dumps({'scope':'independent Python numerical reference; no R execution; no coverage simulation','passed':sum(x['pass'] for x in checks),'total':len(checks),'checks':checks},indent=2)+'\n');print(f'{len(checks)}/{len(checks)} independent checks passed')
