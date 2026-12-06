"""Independent reference checks: sampling laws and fixed/refitted H/E geometry.
Does not execute R or prove R implementation equivalence.
"""
import json, sys
from pathlib import Path
from itertools import product
import numpy as np
from scipy.linalg import eigh
from scipy.stats import multinomial
from collections import Counter

checks = []
def check(name, condition):
    checks.append({'test': name, 'pass': bool(condition)})
def close(a,b): return np.allclose(a,b,rtol=1e-10,atol=1e-10)
def moments(x,g,f,a):
    w=f*a; m=np.average(x,axis=0,weights=w); H=np.zeros((x.shape[1],)*2); E=H.copy()
    for z in np.unique(g):
        k=g==z; zmean=np.average(x[k],axis=0,weights=w[k]); d=x[k]-zmean
        E+=(d*w[k,None]).T@d; H+=sum(w[k])*np.outer(zmean-m,zmean-m)
    d=x-m; T=(d*w[:,None]).T@d
    return H,E,T
# Exact sampling-law parity with expanded observations, including multiplicity.
f=np.array([1,2,1]); expanded=np.repeat(np.arange(3),f); n=len(expanded)
counts=Counter(tuple(np.bincount(expanded[list(idx)],minlength=3)) for idx in product(range(n),repeat=n))
check('expanded enumeration total',sum(counts.values())==n**n)
check('compressed multinomial law exact',all(close(num/n**n,multinomial.pmf(k,n,f/n)) for k,num in counts.items()))
check('probability sums to one',close(sum(multinomial.pmf(k,n,f/n) for k in counts),1))
rng=np.random.default_rng(2026); x=rng.normal(size=(24,3)); g=np.repeat(np.arange(3),8); x+=g[:,None]*np.array([.8,.4,.2]); f=np.tile([1,2,1,3],6); a=np.linspace(.5,2,24)
def plan(seed, stratified=True):
    r=np.random.default_rng(seed); C=np.zeros((24,50),int)
    for z in (np.unique(g) if stratified else [None]):
        i=np.flatnonzero(g==z) if z is not None else np.arange(24)
        C[i,:]=r.multinomial(sum(f[i]),f[i]/sum(f[i]),size=50).T
    return C
C=plan(45); check('seed reproducibility',np.array_equal(C,plan(45))); check('different seed',not np.array_equal(C,plan(46)))
check('stratified totals',all(np.all(C[g==z].sum(axis=0)==sum(f[g==z])) for z in np.unique(g)))
check('ordinary total',np.all(plan(45,False).sum(axis=0)==sum(f)))
check('count support',np.all(C>=0) and np.issubdtype(C.dtype,np.integer))
# Fixed-case weights preserved under individual-frequency expansion.
for weighted in [False,True]:
    errs=[]; roots=[]; closure=[]
    aw=a if weighted else np.ones_like(a)
    for k in C.T:
        ids=np.repeat(np.arange(len(x)),k)
        H,E,T=moments(x,g,k,aw); h,e,t=moments(x[ids],g[ids],np.ones(len(ids)),aw[ids])
        errs.append(max(np.max(abs(H-h)),np.max(abs(E-e)),np.max(abs(T-t))))
        roots.append(close(eigh(H,E,eigvals_only=True),eigh(h,e,eigvals_only=True)))
        closure.append(close(T,H+E))
    check(f'expansion moments weighted={weighted}',max(errs)<1e-9)
    check(f'expansion roots weighted={weighted}',all(roots))
    check(f'SSCP closure weighted={weighted}',all(closure))
# Whole blocks across treatments: each cluster gets one common multiplier.
block=np.tile(np.arange(8),3); M=rng.multinomial(8,np.repeat(1/8,8),size=50).T; B=M[block]
check('whole block counts shared',np.array_equal(B[:8],B[8:16]) and np.array_equal(B[:8],B[16:]))
check('number of sampled clusters fixed',np.all(M.sum(axis=0)==8))
check('balanced cross-treatment blocks preserve group totals',all(np.all(B[g==z].sum(axis=0)==8) for z in np.unique(g)))
# Nested clusters: variable cluster sizes mean row totals need not stay fixed.
cluster=np.repeat(np.arange(9),[1,2,5,2,2,4,1,3,4]); nested=np.zeros((9,50),int)
for z in range(3): nested[z*3:z*3+3]=rng.multinomial(3,[1/3]*3,size=50).T
check('nested cluster totals',all(np.all(nested[z*3:z*3+3].sum(axis=0)==3) for z in range(3)))
check('nested row totals may change',np.any(nested[cluster].sum(axis=0)!=24))
# Fixed lambda versus adaptive conditioning formula, numerical not statistical tuning.
for target in ['ridge','shrinkage']:
    good=[]; fixed=[]
    for k in C.T:
        _,E,_=moments(x,g,k,np.ones_like(a)); S=E/(sum(k)-3)
        D=np.repeat(np.mean(np.diag(S)),3) if target=='ridge' else np.diag(S)
        T=np.diag(D); ev=eigh(S/np.sqrt(np.outer(D,D)),eigvals_only=True); lo=max(0,ev[0]); hi=ev[-1]; cm=20
        delta=max(0,hi/cm-lo); lam=max(delta/(delta+1-1/cm),min(.25,max(.01,3/53)))
        Sr=(1-lam)*S+lam*T
        good.append(np.linalg.cond(Sr/np.sqrt(np.outer(D,D)))<=cm*(1+1e-9))
        fixed.append(np.min(eigh(.83*S+.17*T,eigvals_only=True))>0)
    check(target+' automatic target condition',all(good))
    check(target+' fixed positive definite',all(fixed))
# Missing/undersampled groups in ordinary bootstrap: exact probability for n=4.
small=list(product(range(4),repeat=4)); fails=sum(sum(i<2 for i in s)!=2 for s in small)
check('ordinary missing/undersampled group probability',close(fails/4**4,.625))
result={'scope':'Independent Python sampling law and mathematical checks; not R execution','passed':sum(c['pass'] for c in checks),'total':len(checks),'checks':checks}
print(json.dumps(result,indent=2))
if len(sys.argv)>1: Path(sys.argv[1]).write_text(json.dumps(result,indent=2)+'\n')
sys.exit(int(result['passed']!=result['total']))
