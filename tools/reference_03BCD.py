"""Independent matrix reference; never executes R."""
import argparse, csv, json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from sklearn.datasets import load_iris
p=argparse.ArgumentParser();p.add_argument('--output',type=Path);p.add_argument('--table',type=Path);a=p.parse_args()
checks=[]
def ck(phase,label,value):checks.append(dict(phase=phase,check=label,passed=bool(value)))
def eq(x,y):return np.allclose(x,y,atol=1e-8,rtol=1e-7,equal_nan=True)
def moments(x,g,w=None):
    if w is None:w=np.ones(len(x))
    z=x-np.average(x,axis=0,weights=w);T=z.T@(w[:,None]*z); E=np.zeros_like(T); H=np.zeros_like(T)
    for k in np.unique(g):
        idx=g==k;v=x[idx];ww=w[idx];mu=np.average(v,axis=0,weights=ww);d=v-mu;E+=d.T@(ww[:,None]*d);d=mu-np.average(x,axis=0,weights=w);H+=ww.sum()*np.outer(d,d)
    return E,H,T

def solve(E,H):
    l,V=eigh(H,E);keep=l>max(l)*1e-10;return l[keep][::-1],V[:,keep][:,::-1]
def comp(M,A):
    C=M@A;v=np.sum(A*C,axis=0);d=np.diag(M);den=np.sqrt(np.outer(d,v));r=np.divide(C,den,out=np.full_like(C,np.nan),where=den>0);return r,A*C/v,np.abs(A)*np.sqrt(d[:,None]/v)
x,g=load_iris(return_X_y=True); E,H,T=moments(x,g);l,A=solve(E,H);w=l/l.sum();s=x@A
r,d,b=comp(T,A)
ck('03B','global correlations match direct Pearson',eq(r,np.corrcoef(x.T,s.T)[:4,4:]))
res=x.copy();sr=s.copy()
for k in np.unique(g):
    i=g==k;res[i]-=res[i].mean(0);sr[i]-=sr[i].mean(0)
ck('03B','within correlations match residual Pearson',eq(comp(E,A)[0],np.corrcoef(res.T,sr.T)[:4,4:]))
means=np.array([x[g==k].mean(0) for k in np.unique(g)])
ck('03B','between correlations match centroid Pearson for balanced groups',eq(comp(H,A)[0],np.corrcoef(means.T,(means@A).T)[:4,4:]))
ck('03B','squared association not unit sum',np.any(np.abs((r*r).sum(0)-1)>.01))
ck('03B','normalized squares unit sum',eq((r*r/(r*r).sum(0)).sum(0),1))
ck('03B','undefined zero variance',np.isnan(comp(np.diag([1.,0]),np.ones((2,1)))[0][1,0]))
ck('03C','potency bounded',np.all((r*r@w>=0)&(r*r@w<=1)))
ck('03C','global truncated potency retains share',eq((comp(T,A[:,:1])[0]**2)@w[:1],(r[:,0]**2)*w[0]))
ck('03C','global and retained differ when truncated',not eq(r[:,0]**2*w[0],r[:,0]**2))
ck('03C','full weights sum to one',eq(w.sum(),1))
e=comp(E,A)[1]; h=comp(H,A)[1]
ck('03D','parallel E equals H',eq(e,h));ck('03D','parallel E equals total',eq(e,d));ck('03D','axis conservation',eq(e.sum(0),1));ck('03D','weighted parallel conservation',eq((e@w).sum(),1));ck('03D','candidate magnitude not constrained to unit sum',np.any(abs(b.sum(0)-1)>.01));ck('03D','sign flip invariance',eq(comp(E,-A)[1],e));ck('03D','negative ratio preserved',comp(np.array([[1,.8],[.8,1]]),np.array([[1.],[-.4]]))[1][1,0]<0)
D=np.diag([10.,.2,2.,3.]);E2,H2,T2=moments(x@D,g);l2,A2=solve(E2,H2)
ck('03D','unit change parallel invariance',eq(comp(E2,A2)[1],e));ck('03C','unit change potency invariance',eq(comp(T2,A2)[0]**2@(l2/l2.sum()),r*r@w))
f=np.resize([1,2,3],len(x)); Ef,Hf,Tf=moments(x,g,f); Er,Hr,Tr=moments(np.repeat(x,f,axis=0),np.repeat(g,f));lf,Af=solve(Ef,Hf);lr,Ar=solve(Er,Hr)
ck('03B','frequency expansion scatter equality',eq(Ef,Er) and eq(Hf,Hr) and eq(Tf,Tr));ck('03D','frequency expansion DRC',eq(comp(Ef,Af)[1],comp(Er,Ar)[1]))
R=.6*E+.4*np.eye(4)*np.trace(E)/4;ll,AA=solve(R,H)
ck('03B','regularized observed and fitted correlations differ',not eq(comp(E,AA)[0],comp(R,AA)[0]));ck('03D','regularized fitted ratio equals H',eq(comp(R,AA)[1],comp(H,AA)[1]));ck('03D','regularized empirical ratio differs',not eq(comp(E,AA)[1],comp(R,AA)[1]))
# Adjusted multivariate hypothesis from a full model with one nuisance covariate.
Z=np.column_stack([np.ones(len(x)),g==1,g==2,x[:,2]])
Y=x[:,:2]; B=np.linalg.lstsq(Z,Y,rcond=None)[0]; Q=Y-Z@B; Et=Q.T@Q
L=np.eye(4)[1:3]; LB=L@B; Ht=LB.T@np.linalg.solve(L@np.linalg.solve(Z.T@Z,L.T),LB)
Tt=(Y-Y.mean(0)).T@(Y-Y.mean(0)); lt,At=solve(Et,Ht)
ck('03B','term total structure equals score correlation',eq(comp(Tt,At)[0],np.corrcoef(Y.T,(Y@At).T)[:2,2:]))
ck('03B','term H+E differs from global T',not eq(Ht+Et,Tt))
ck('03D','term fitted ratio equals hypothesis ratio',eq(comp(Et,At)[1],comp(Ht,At)[1]))
# Rounded numbers from Thomas proceedings Table 3, no original data reconstruction.
ck('03D','published rounded example products',np.allclose(np.array([.440,.352,.342,.287])*np.array([.719,.753,.708,.613]),[.317,.265,.242,.176],atol=.001))
if a.table:
    with a.table.open('w',newline='') as f:
        out=csv.writer(f);out.writerow(['variable','potency_total','parallel_drc_can1','parallel_drc_can2','weighted_parallel_drc','total_normalized_candidate_can1','total_normalized_candidate_can2'])
        for j,name in enumerate(load_iris().feature_names):out.writerow([name,(r*r@w)[j],*e[j],(e@w)[j],*b[j]])
result=dict(scope='independent Python reference, not R execution',passed=sum(c['passed'] for c in checks),total=len(checks),checks=checks)
if a.output:a.output.write_text(json.dumps(result,indent=2)+'\n')
print(f"{result['passed']}/{result['total']}");print('\n'.join(f"{c['phase']} {c['passed']} {c['check']}" for c in checks));raise SystemExit(result['passed']!=result['total'])
