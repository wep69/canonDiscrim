"""Independent numerical references; does NOT execute canonDiscrim or R."""
from pathlib import Path
import argparse, itertools, json, math, time, platform
import numpy as np
import pandas as pd
import scipy
from scipy.linalg import eigh
from sklearn.datasets import load_iris
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from statsmodels.multivariate.manova import MANOVA
import sklearn, statsmodels
ap=argparse.ArgumentParser(); ap.add_argument('--out',type=Path,default=Path('.')); args=ap.parse_args(); args.out.mkdir(parents=True,exist_ok=True)
rng=np.random.default_rng(20261205); checks=[]; rows=[]; importance=[]
def check(name,ok):
    checks.append(dict(check=name,passed=bool(ok)))
    if not ok: raise AssertionError(name)
def he(X,g):
    lev,ix=np.unique(g,return_inverse=True); counts=np.bincount(ix); means=np.array([X[ix==i].mean(0) for i in range(len(lev))]); W=X-means[ix]; D=means-X.mean(0); H=(D.T*counts)@D; E=W.T@W; T=(X-X.mean(0)).T@(X-X.mean(0)); return H,E,T,means,counts,ix
def crit(H,E):
    roots=eigh(H,E,eigvals_only=True); roots=np.maximum(roots,0); return np.array([sum(roots/(1+roots)),np.exp(-np.log1p(roots).sum()),sum(roots),max(roots)])
def compare(name,X,g):
    n,p=X.shape; H,E,T,M,c,ix=he(X,g); G=len(c); df=n-G
    start=time.perf_counter(); root,A=eigh(H,E); order=np.argsort(root)[::-1][:min(p,G-1)]; root=root[order]; A=A[:,order]*np.sqrt(df); elapsed=time.perf_counter()-start
    check(name+': SSCP closure',np.allclose(T,H+E,rtol=1e-8,atol=1e-8*max(abs(T.ravel())))); check(name+': normalization',np.allclose(A.T@E@A/df,np.eye(len(root)),atol=1e-7)); check(name+': eigen residual',np.allclose(H@A,(E@A)*root,rtol=1e-6,atol=1e-7*max(abs((H@A).ravel()))))
    # statsmodels independent multivariate OLS test. Exog is intercept + group indicators.
    ex=np.column_stack([np.ones(n),np.eye(G)[ix,1:]]); L=np.eye(G)[1:]; tab=MANOVA(X,ex).mv_test([('groups',L)]).results['groups']['stat']; vals=crit(H,E); ref=tab.loc[['Pillai\'s trace','Wilks\' lambda','Hotelling-Lawley trace','Roy\'s greatest root'],'Value'].to_numpy(float)
    check(name+': statsmodels MANOVA',np.allclose(vals,ref,rtol=2e-6,atol=1e-8));
    # sklearn LDA covariance is ML rather than pooled unbiased; compare discriminant subspaces, not probabilities.
    # Work in variance-standardized response coordinates to avoid scale-induced numerical issues.
    sd=X.std(0,ddof=1); lda=LinearDiscriminantAnalysis(solver='svd').fit(X/sd,g); B=lda.scalings_[:,:len(root)]; U=np.linalg.qr(A*sd[:,None])[0]; V=np.linalg.qr(B)[0]; dist=np.linalg.norm(U@U.T-V@V.T,'fro'); check(name+': sklearn LDA subspace',dist<1e-5)
    D=A*(T@A)/np.sum(A*(T@A),axis=0); Dt=np.abs(A)*np.sqrt(np.diag(T)[:,None]/np.sum(A*(T@A),axis=0)); check(name+': parallel DRC conservation',np.allclose(D.sum(0),1)); check(name+': total DRC bound',np.all(np.abs(D)<=Dt+1e-8));
    for j in range(p):
        for k in range(len(root)): importance.append(dict(scenario=name,variable=j+1,axis=k+1,parallel_drc=D[j,k],total_drc=Dt[j,k]))
    for label,a,b in zip(['Pillai','Wilks','Hotelling-Lawley','Roy'],vals,ref): rows.append(dict(scenario=name,n=n,p=p,groups=G,metric=label,native_reference=a,external_reference=b,absolute_error=abs(a-b),subspace_distance=dist,solver_seconds=elapsed,external='statsmodels MANOVA / sklearn LDA (subspace)'))
    # Exact Shapley independently via all permutations (p <= 6) and subset-weight formula.
    full=(1<<p)-1; v={0:0.}
    for mask in range(1,full+1):
        idx=[i for i in range(p) if mask>>i&1]; v[mask]=crit(H[np.ix_(idx,idx)],E[np.ix_(idx,idx)])[0]
    phi=np.zeros(p); perm=np.zeros(p)
    for j in range(p):
        for m in range(full+1):
            if m>>j&1: continue
            k=m.bit_count(); phi[j]+=(v[m|1<<j]-v[m])/(p*math.comb(p-1,k))
    for q in itertools.permutations(range(p)):
        m=0
        for j in q: perm[j]+=v[m|1<<j]-v[m]; m|=1<<j
    perm/=math.factorial(p); check(name+': Shapley conservation',np.isclose(phi.sum(),v[full])); check(name+': permutation equivalence',np.allclose(phi,perm)); check(name+': monotonic marginal attribution',np.min(phi)>-1e-8)
X,g=load_iris(return_X_y=True); compare('iris',X,g); compare('iris_rescaled',X*np.array([.1,10,3,0.5]),g)
for name,counts,p,rho in [('two_groups',[28,43],4,.4),('four_groups',[20]*4,5,.5),('unbalanced',[12,31,51],5,.2),('correlated',[35]*3,6,.98),('weak_signal',[30]*3,4,.1)]:
    g=np.repeat(np.arange(len(counts)),counts); S=(1-rho)*np.eye(p)+rho*np.ones((p,p)); m=rng.normal(size=(len(counts),p))*(.15 if name=='weak_signal' else 1.); X=rng.multivariate_normal(np.zeros(p),S,len(g))+m[g]; compare(name,X,g)
pd.DataFrame(rows).to_csv(args.out/'external_benchmark_reference.csv',index=False);pd.DataFrame(importance).to_csv(args.out/'drc_benchmark_reference.csv',index=False)
result=dict(scope='Independent Python numerical reference, no R or canonDiscrim executed',seed=20261205,passed=sum(x['passed'] for x in checks),total=len(checks),checks=checks,versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,sklearn=sklearn.__version__,statsmodels=statsmodels.__version__))
(args.out/'benchmark_results.json').write_text(json.dumps(result,indent=2)+'\n');print(f"{result['passed']}/{result['total']} independent checks passed; {len(rows)} criterion comparisons.")
