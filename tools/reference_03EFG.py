#!/usr/bin/env python3
"""Independent numerical reference for signed centroid attribution and H/E deletion.
Does not import or execute the R implementation."""
import argparse, csv, json
from pathlib import Path
import numpy as np
from scipy.linalg import eigvalsh
from sklearn.datasets import load_iris

checks=[]
def check(name, actual, expected, rtol=1e-9, atol=1e-9):
    ok=bool(np.allclose(actual,expected,rtol=rtol,atol=atol))
    checks.append({'check':name,'pass':ok})
    if not ok: raise AssertionError(name)

def fit(X,g,w=None):
    w=np.ones(len(X)) if w is None else np.asarray(w)
    levels=np.unique(g); means=np.array([np.average(X[g==l],axis=0,weights=w[g==l]) for l in levels]); mass=np.array([w[g==l].sum() for l in levels]); center=np.average(X,axis=0,weights=w)
    Z=X-means[np.searchsorted(levels,g)]; E=(Z*w[:,None]).T@Z
    Q=means-center; H=(Q*mass[:,None]).T@Q
    return means,E,H,w.sum()-len(levels)
def pair(M,S):
    pairs=[]
    for i in range(len(M)):
        for j in range(i+1,len(M)):
            d=M[i]-M[j]; v=d*np.linalg.solve(S,d); pairs.append((i,j,v))
    return pairs

def criteria(H,E):
    if not len(E): return np.zeros(4)
    r=np.maximum(eigvalsh(H,E),0)
    return np.array([np.log1p(r).sum(),(r/(1+r)).sum(),r.sum(),r.max()])
def losses(H,E):
    full=criteria(H,E); reduced=np.array([criteria(np.delete(np.delete(H,j,0),j,1),np.delete(np.delete(E,j,0),j,1)) for j in range(len(E))]); return full,reduced,full-reduced

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path);parser.add_argument('--table',type=Path);parser.add_argument('--pairs',type=Path);args=parser.parse_args()
    iris=load_iris(); X,g=iris.data,iris.target; M,E,H,df=fit(X,g); S=E/df
    p=pair(M,S); vals=np.array([v for _,_,v in p]); d2=vals.sum(axis=1); ss=vals.sum(axis=0); frac=ss/ss.sum()
    check('Iris pair totals match quadratic form',d2,[(M[i]-M[j])@np.linalg.solve(S,M[i]-M[j]) for i,j,_ in p]); check('Iris Singh fractions sum one',frac.sum(),1);check('Iris signed component conservation',ss.sum(),d2.sum()); absolute=np.abs(ss); af=absolute/absolute.sum(); check('absolute sum variant nonnegative',np.all(af>=0),True); check('absolute sum variant normalized',af.sum(),1); check('Iris signed and absolute totals differ',absolute.sum()>d2.sum(),True)
    # Reversal and scale invariance, including an explicit suppressor example.
    d=np.array([1.,.2]); C=np.array([[1.,.8],[.8,1.]])
    v=d*np.linalg.solve(C,d); check('negative component retained',v[1]<0,True);check('pair reversal invariance',(-d)*np.linalg.solve(C,-d),v)
    scale=np.array([2,.5,3,7]); M2,E2,H2,df2=fit(X*scale,g)
    check('Iris pair scale invariance',np.array([v for _,_,v in pair(M2,E2/df2)]),vals)
    w=np.resize(np.arange(1,4),len(X)); idx=np.repeat(np.arange(len(X)),w); A,B,C1,n=fit(X,g,w); A2,B2,C2,n2=fit(X[idx],g[idx]);check('frequency means',A,A2);check('frequency covariance',B/n,B2/n2);check('frequency attribution',np.array([v for _,_,v in pair(A,B/n)]),np.array([v for _,_,v in pair(A2,B2/n2)]))
    full,red,loss=losses(H,E); check('nonnegative Iris losses',np.all(loss>=-1e-10),True);check('classical Wilks log determinant',full[0],np.linalg.slogdet(E+H)[1]-np.linalg.slogdet(E)[1]);check('partial lambda ratio',np.exp(-loss[:,0]),[np.exp(-full[0])/np.exp(-r[0]) for r in red]);check('loss unit invariance',losses(H2,E2)[2],loss)
    for j in range(X.shape[1]):
        _,e,h,_=fit(np.delete(X,j,axis=1),g);check(f'variable {j+1} deletion versus independent refit',red[j],criteria(h,e))
    check('univariate reduced empty value',losses(H[:1,:1],E[:1,:1])[1],np.zeros((1,4)))
    # Direct 2-response ANCOVA Wilks ratio for one variable (univariate partial test).
    j=0; k=[1,2,3]; A=E+H; conditional=lambda C: C[j,j]-C[j,k]@np.linalg.solve(C[np.ix_(k,k)],C[k,j]);check('conditional Wilks via Schur complements',np.exp(-loss[j,0]),conditional(E)/conditional(A))
    # Fixed regularization versus submatrix retuning: no equivalence asserted.
    Er=E+0.2*np.trace(E)/len(E)*np.eye(len(E)); f,r,l=losses(H,Er);check('ridge fixed losses nonnegative',np.all(l>=-1e-10),True);check('ridge fixed geometry finite',np.isfinite(l).all(),True)
    # Adjusted term H from nested linear models, independent of global T.
    D=np.column_stack([np.ones(len(X)),g==1,g==2,X[:,2]]); Dr=D[:,[0,3]]; Y=X[:,:2]
    def err(D,Y): Z=Y-D@np.linalg.lstsq(D,Y,rcond=None)[0];return Z.T@Z
    e=err(D,Y);h=err(Dr,Y)-e; f,r,l=losses(h,e);check('term loss nonnegative',np.all(l>=-1e-10),True)
    for j in range(2):
        y=np.delete(Y,j,1);ej=err(D,y);hj=err(Dr,y)-ej;check(f'term reduced {j+1} vs direct regression',r[j],criteria(hj,ej))
    names=['Sepal.Length','Sepal.Width','Petal.Length','Petal.Width']; meth=['wilks_partial','pillai_loss','hotelling_lawley_loss','roy_loss']; rows=[]
    for j,n in enumerate(names):
        rows.append(dict(variable=n,method_id='singh',estimate=float(frac[j]),full=float(ss.sum()),reduced='',metric='observed_pooled_covariance'))
        rows.append(dict(variable=n,method_id='singh',estimate=float(af[j]),full=float(absolute.sum()),reduced='',metric='observed_pooled_covariance_abs_sum'))
        for k,m in enumerate(meth):rows.append(dict(variable=n,method_id=m,estimate=float(loss[j,k]),full=float(full[k]),reduced=float(red[j,k]),metric='observed_HE_fixed'))
    if args.table:
        with args.table.open('w',newline='') as f: w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    if args.pairs:
        with args.pairs.open('w',newline='') as f:
            w=csv.writer(f);w.writerow(['pair_id','group1','group2','variable','contribution','distance_squared','fraction']);
            for k,(i,j,v) in enumerate(p):
                for n,z in zip(names,v):w.writerow([f'pair_{k+1}',iris.target_names[i],iris.target_names[j],n,z,v.sum(),z/v.sum()])
    result={'scope':'Independent Python mathematical reference; not R validation','passed':sum(x['pass'] for x in checks),'total':len(checks),'checks':checks}
    if args.output:args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(f"{result['passed']}/{result['total']} reference checks passed")
if __name__=='__main__':main()
