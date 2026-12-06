#!/usr/bin/env python3
"""Independent numerical oracle, not an execution of R code."""
import argparse,csv,json,itertools,math
from pathlib import Path
import numpy as np
from scipy.linalg import eigvalsh
from sklearn.datasets import load_iris
from reference_03EFG import fit
NAMES=['log_wilks','pillai','hotelling_lawley','roy']
checks=[]
def check(name,a,b=True,atol=1e-9):
    ok=bool(np.allclose(a,b,rtol=1e-9,atol=atol)); checks.append({'check':name,'pass':ok})
    if not ok: raise AssertionError(name)
def game(H,E):
    p=len(E); V={}
    for k in range(p+1):
        for S in itertools.combinations(range(p),k):
            if not S: V[S]=np.zeros(4); continue
            r=np.maximum(eigvalsh(H[np.ix_(S,S)],E[np.ix_(S,S)]),0)
            V[S]=np.array([np.log1p(r).sum(),(r/(1+r)).sum(),r.sum(),r.max()])
    return V
def exact(V,p):
    phi=np.zeros((p,4)); C=np.zeros((p,p,4))
    for j in range(p):
        rest=[i for i in range(p) if i!=j]
        for k in range(p):
            ds=[V[tuple(sorted((*S,j)))]-V[S] for S in itertools.combinations(rest,k)]
            C[j,k]=np.mean(ds,axis=0)
            for d in ds: phi[j]+=d/(p*math.comb(p-1,k))
    return phi,C
def marginal(V,ord):
    S=(); d=np.zeros((len(ord),4))
    for j in ord:
        T=tuple(sorted((*S,j))); d[j]=V[T]-V[S]; S=T
    return d
def relation(d,eps):
    if np.all(d>eps): return 'first'
    if np.all(d< -eps): return 'second'
    if np.all(np.abs(d)<=eps): return 'tie'
    return 'undetermined'
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path);ap.add_argument('--table',type=Path);ap.add_argument('--pairs',type=Path);a=ap.parse_args()
    iris=load_iris(); X=iris.data; _,E,H,_=fit(X,iris.target); p=len(E); V=game(H,E); P,C=exact(V,p); full=V[tuple(range(p))]
    allm=np.array([marginal(V,o) for o in itertools.permutations(range(p))])
    rng=np.random.default_rng(2026); mc=np.array([marginal(V,rng.permutation(p)) for _ in range(5000)]); avg=mc.mean(0); se=mc.std(0,ddof=1)/np.sqrt(len(mc))
    for i,k in enumerate(NAMES):
        check(k+' efficiency',P[:,i].sum(),full[i]);check(k+' permutation equivalence',P[:,i],allm[:,:,i].mean(0));check(k+' conditional means',P[:,i],C[:,:,i].mean(1));check(k+' monotonicity',np.min(allm[:,:,i])>=-1e-10);check(k+' MC telescoping',mc[:,:,i].sum(1),np.full(len(mc),full[i]));check(k+' MC accuracy within six SE',np.all(np.abs(avg[:,i]-P[:,i])<=6*se[:,i]+1e-10))
    d=np.array([.01,3,20,2]); V2=game(H*np.outer(d,d),E*np.outer(d,d));check('unit invariance',exact(V2,p)[0],P)
    perm=[3,1,0,2]; check('variable permutation equivariance',exact(game(H[np.ix_(perm,perm)],E[np.ix_(perm,perm)]),p)[0],P[perm]);
    D=np.diag([4.,2.,0.]); A,B=exact(game(D,np.eye(3)),3);check('additive log Wilks',A[:,0],np.log1p([4,2,0]));check('dummy variable all criteria',A[2],np.zeros(4));check('additive Hotelling Lawley',A[:,2],[4,2,0]);check('zero game',exact(game(np.zeros((2,2)),np.eye(2)),2)[0],np.zeros((2,4)));check('symmetric variables',exact(game(np.ones((2,2)),np.eye(2)),2)[0][0],exact(game(np.ones((2,2)),np.eye(2)),2)[0][1]);check('univariate',exact(game(np.array([[2.]]),np.eye(1)),1)[0][0],game(np.array([[2.]]),np.eye(1))[(0,)])
    rows=[]; pairs=[]
    for k,criterion in enumerate(NAMES):
        for j,var in enumerate(iris.feature_names): rows.append(dict(variable=var,criterion=criterion,exact=P[j,k],fraction=P[j,k]/full[k],mc_estimate=avg[j,k],mc_se=se[j,k],full_value=full[k],n_permutations=len(mc)))
        for i,j in itertools.combinations(range(p),2):
            S=[s for s in V if i not in s and j not in s]; diff=np.array([V[tuple(sorted((*s,i)))][k]-V[tuple(sorted((*s,j)))][k] for s in S]); eps=1e-9*max(abs(full[k]),np.finfo(float).eps); co=relation(diff,eps); cn=relation(C[i,:,k]-C[j,:,k],eps); ge=relation(P[i,k]-P[j,k],eps)
            check(f'{criterion} pair {i}-{j} dominance hierarchy', (co not in ['first','second'] or cn==co) and (cn not in ['first','second'] or ge==cn)); pairs.append(dict(criterion=criterion,variable1=iris.feature_names[i],variable2=iris.feature_names[j],complete=co,conditional=cn,general=ge))
    for path,data in [(a.table,rows),(a.pairs,pairs)]:
        if path:
            with path.open('w',newline='') as f: w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    res={'scope':'independent Python oracle; R not executed','passed':sum(x['pass'] for x in checks),'total':len(checks),'checks':checks}
    if a.output:a.output.write_text(json.dumps(res,indent=2)+'\n')
    print(f"{res['passed']}/{res['total']} independent checks passed")
if __name__=='__main__':main()
