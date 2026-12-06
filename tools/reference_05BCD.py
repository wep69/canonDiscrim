"""Independent numerical reference, not an execution of the R package."""
from pathlib import Path
import csv, json, sys
from itertools import combinations, permutations
import numpy as np
from scipy.linalg import eigh, svd
from scipy.stats import norm
from sklearn.datasets import load_iris

checks=[]
def check(name, condition):
    checks.append({'check':name,'pass':bool(condition)})
    if not condition: raise AssertionError(name)
def unit(A): return A/np.linalg.norm(A,axis=0)
def blocks(z,k,tol=.05):
    z=z[z>0]; ids=np.r_[0,np.cumsum((z[:-1]-z[1:])/z[:-1]>tol)]
    return np.bincount(ids)[ids[:k]], k<len(z) and ids[k-1]==ids[k]
def match(A,B,L,z,w,tol=.05,cos=.7,margin=.05):
    k=A.shape[1]; C=unit(L@A).T@unit(L@B); D=abs(C)
    sa,ba=blocks(z,k,tol); sb,bb=blocks(w,k,tol)
    best=D.argmax(1); inv=D.argmax(0); signs=np.full(k,np.nan)
    for i,j in enumerate(best):
        other=max(np.max(np.delete(D[i],j)),np.max(np.delete(D[:,j],i))) if k>1 else 0
        if sa[i]==sb[j]==1 and inv[j]==i and D[i,j]>=cos and D[i,j]-other>=margin: signs[i]=np.sign(C[i,j])
    return best,signs,not(ba or bb)
def subspace(A,B):
    Q=np.linalg.svd(unit(A),full_matrices=False)[0]; P=np.linalg.svd(unit(B),full_matrices=False)[0]
    u,d,vt=svd(P.T@Q); return np.degrees(np.arccos(np.clip(d,0,1))),np.linalg.norm(Q@Q.T-P@P.T),P@u@vt,Q
A=np.eye(4)[:,:2]; z=np.array([5.,1.,0.,0.]); I=np.eye(4)
j,s,ok=match(A,A[:,::-1]*[-1,1],I,z,z)
check('permutation recovered', np.array_equal(j,[1,0])); check('sign recovered',np.array_equal(s,[1,-1]));check('full span accepted',ok)
near=np.array([5,4.95,0,0]);check('near tie withheld',np.isnan(match(A,A,I,near,near)[1]).all())
check('boundary near tie withheld',not match(A[:,:1],A[:,:1],I,near,near)[2]);check('isolated cutoff accepted',match(A[:,:1],A[:,:1],I,z,z)[2])
B=np.array([[1,1],[1,-1],[0,0],[0,0]])/np.sqrt(2)
check('ambiguous mixing rejected',np.isnan(match(A,B,I,z,z)[1]).all())
check('orthogonal wrong direction rejected',np.isnan(match(A[:,:1],I[:,2:3],I,z,z)[1]).all())
ang,dist,P,Q=subspace(A,A@np.array([[2.,-1.],[1.,3.]]));check('angles invariant',max(ang)<1e-5);check('projector invariant',dist<1e-12);check('Procrustes orthonormal bases',np.allclose(P,Q))

def fit(X,g):
    m=X.mean(0); H=np.zeros((X.shape[1],)*2); E=H.copy(); means=[]
    for v in np.unique(g):
        Y=X[g==v]; mu=Y.mean(0); means.append(mu); E+=(Y-mu).T@(Y-mu); H+=len(Y)*np.outer(mu-m,mu-m)
    r,a=eigh(H,E); r=r[::-1]; a=a[:,::-1]; r[r<r[0]*1e-10]=0
    a=a[:,:2]*np.sqrt(len(X)-len(means)); a*=np.sign(a[np.argmax(abs(a),axis=0),np.arange(2)])
    return H,E,a,r,np.array(means)
def point(H,E,A,roots,means):
    T=H+E; V=T@A; d=np.sum(A*V,axis=0); corr=V/np.sqrt(np.outer(np.diag(T),d)); par=A*V/d; total=abs(A)*np.sqrt(np.diag(T))[:,None]/np.sqrt(d)
    D=np.array([m-n for m,n in combinations(means,2)]); S=E/(150-3); signed=(D*np.linalg.solve(S,D.T).T).sum(0); singh=signed/signed.sum()
    W=roots[:2]/roots[:2].sum(); potency=corr**2@W
    def value(S):
        if not S:return 0.
        ix=np.ix_(S,S); rr=eigh(H[ix],E[ix],eigvals_only=True);return np.sum(rr/(1+rr))
    p=len(A); phi=np.zeros(p)
    for order in permutations(range(p)):
        prev=[]; v=0.
        for j in order:
            prev.append(j); w=value(prev);phi[j]+=w-v;v=w
    phi/=24
    return {'structure_total':corr,'parallel_drc':par,'total_drc':total,'power':potency,'singh_signed':singh,'shapley_pillai':phi}
X,g=load_iris(return_X_y=True); f=fit(X,g); H,E,A,z,means=f; L=np.linalg.cholesky(E/abs(E).max()).T
p=point(*f)
check('parallel conservation',np.allclose(p['parallel_drc'].sum(0),1))
check('total magnitude bounds parallel',np.all(abs(p['parallel_drc'])<=p['total_drc']+1e-12))
check('Singh conservation',np.isclose(p['singh_signed'].sum(),1))
check('Shapley efficiency',np.isclose(p['shapley_pillai'].sum(),np.sum(z/(1+z))))
scale=np.diag([.01,100,3,1]); A2=np.linalg.solve(scale,A); E2=scale@E@scale; L2=np.linalg.cholesky(E2/abs(E2).max()).T
check('common metric matching invariant to measurement units',np.array_equal(match(A,A,L,z,z)[0],match(A2,A2,L2,z,z)[0]))
R=499; rng=np.random.default_rng(2026); vals={m:[] for m in p}; acc=np.zeros((R,2),bool); angles=[]; pillai_full=[]
for b in range(R):
    ix=np.concatenate([rng.choice(np.flatnonzero(g==v),size=sum(g==v),replace=True) for v in np.unique(g)])
    fb=fit(X[ix],g[ix]); hb,eb,ab,zb,mb=fb; jj,ss,bound=match(A,ab,L,z,zb); acc[b]=np.isfinite(ss)
    angles.append(max(subspace(L@A,L@ab)[0])); pillai_full.append(np.sum(zb/(1+zb))); q=point(*fb)
    for m,v in q.items():
        if v.ndim==2:
            v=v[:,jj].copy(); v[:,~acc[b]]=np.nan
            if m=='structure_total':v=v*ss
        elif m=='power' and not bound:v=np.full_like(v,np.nan)
        vals[m].append(v)
check('resampling plan count',len(angles)==R);check('global contributions available',np.isfinite(vals['shapley_pillai']).all());check('bootstrap Shapley conservation',np.allclose(np.sum(vals['shapley_pillai'],axis=1),pillai_full))
check('axis missingness follows matching',np.array_equal(np.isfinite(np.array(vals['parallel_drc'])[:,0,:]),acc))
check('aligned parallel conservation',np.allclose(np.nansum(vals['parallel_drc'],axis=1)[acc],1))
# Independent interval arithmetic and availability gates.
def interval(v,theta,level=.95,method='percentile',min_valid=100,min_fraction=.8,min_tail=5):
    v=np.array(v); n=len(v); v=v[np.isfinite(v)]; a=(1-level)/2
    if len(v)<min_valid or len(v)/n<min_fraction or len(v)*a+1e-12<min_tail:return [np.nan,np.nan]
    q=np.quantile(v,[a,1-a]); bias=v.mean()-theta
    return {'percentile':q,'basic':2*theta-q[::-1],'normal':theta-bias+np.array([-1,1])*norm.ppf(1-a)*v.std(ddof=1)}[method]
check('percentile endpoints',np.allclose(interval(range(1,6),2,.6,min_valid=2,min_tail=1),[1.8,4.2]))
check('basic endpoints',np.allclose(interval(range(1,6),2,.6,'basic',2,.8,1),[-.2,2.2]))
check('normal centered by bias',np.isclose(np.mean(interval(range(1,6),2,.6,'normal',2,.8,1)),1))
check('failure proportion blocks intervals',np.isnan(interval([1,2,np.nan,np.nan,np.nan],2,.6,min_valid=2,min_tail=1)).all())
check('tail precision gate',np.isnan(interval(np.arange(100),20)).all())
check('constant bootstrap intervals',np.allclose(interval(np.repeat(2.,250),2),[2,2]))
out=Path(sys.argv[1]) if len(sys.argv)>1 else Path('.')
out.mkdir(parents=True,exist_ok=True)
with (out/'iris_bootstrap_reference.csv').open('w',newline='') as handle:
    wr=csv.writer(handle);wr.writerow(['method','variable','dimension','estimate','R_requested','R_valid','mean','bias','se','lower95','upper95'])
    for m,theta in p.items():
        array=np.array(vals[m]);
        for idx in np.ndindex(theta.shape):
            v=array[(slice(None),)+idx];vv=v[np.isfinite(v)]; ci=interval(v,theta[idx]);wr.writerow([m,load_iris().feature_names[idx[0]],idx[1]+1 if len(idx)==2 else '',theta[idx],R,len(vv),vv.mean() if len(vv) else '',vv.mean()-theta[idx] if len(vv) else '',vv.std(ddof=1) if len(vv)>1 else '',*ci])
(out/'reference_results.json').write_text(json.dumps({'scope':'independent Python numerical reference, not R execution','checks':checks,'passed':sum(x['pass'] for x in checks),'total':len(checks),'iris_R':R,'accepted_axes':acc.sum(0).tolist(),'median_max_angle_deg':float(np.median(angles))},indent=2)+'\n')
print(f'{len(checks)}/{len(checks)} independent checks; Iris R={R}; accepted axes {acc.sum(0).tolist()}')
