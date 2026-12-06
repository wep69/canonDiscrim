"""Independent matrix reference for agricultural designs; no R execution."""
import json, csv, argparse
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from sklearn.datasets import load_iris
p=argparse.ArgumentParser(); p.add_argument('--output',type=Path,required=True); a=p.parse_args(); a.output.mkdir(parents=True,exist_ok=True)
checks=[]; rows=[]
def check(name,condition):
    checks.append({'name':name,'pass':bool(condition)})
def close(name,x,y): check(name,np.allclose(x,y,atol=1e-9,rtol=1e-9))
def ss(X,Y):
    B=np.linalg.lstsq(X,Y,rcond=None)[0]; R=Y-X@B
    return R.T@R,B

def effect(X,Y,indices):
    E,B=ss(X,Y); Z=X[:,[i for i in range(X.shape[1]) if i not in indices]]; E0,_=ss(Z,Y)
    H=E0-E; L=np.eye(X.shape[1])[indices]; LB=L@B
    W=LB.T@np.linalg.solve(L@np.linalg.solve(X.T@X,L.T),LB)
    return E,H,W

def record(label,E,H,df):
    roots=eigh((H+H.T)/2,(E+E.T)/2,eigvals_only=True)[::-1]
    for i,r in enumerate(roots): rows.append(dict(design=label,axis=i+1,root=float(r),residual_df=df))
    check(label+' PSD hypothesis',min(np.linalg.eigvalsh((H+H.T)/2))>=-1e-8)
    check(label+' positive residual',min(np.linalg.eigvalsh(E))>0)

def coding(v):
    lev=np.unique(v); return np.column_stack([(v==j).astype(float)-(v==lev[-1]).astype(float) for j in lev[:-1]])
Y,g=load_iris(return_X_y=True); X=np.column_stack([np.ones(len(g)),coding(g)])
E,H,W=effect(X,Y,[1,2]); mean=Y.mean(0); Ew=sum((Y[g==j]-Y[g==j].mean(0)).T@(Y[g==j]-Y[g==j].mean(0)) for j in np.unique(g)); Hb=sum(sum(g==j)*np.outer(Y[g==j].mean(0)-mean,Y[g==j].mean(0)-mean) for j in np.unique(g))
close('CRD residual direct group moments',E,Ew); close('CRD hypothesis direct group moments',H,Hb); close('CRD Wald equivalence',H,W); close('CRD total decomposition',E+H,(Y-mean).T@(Y-mean)); record('iris_CRD',E,H,len(g)-X.shape[1])
rng=np.random.default_rng(725); b=np.repeat(np.arange(8),6); t=np.tile(np.repeat(np.arange(3),2),8); u=np.tile(np.arange(2),24); A=coding(t); B=coding(u); C=coding(b); AB=A*B
X=np.column_stack([np.ones(len(b)),C,A,B,AB]); Y=X@rng.normal(size=(X.shape[1],3))+rng.normal(size=(len(b),3)); p0=1+C.shape[1]; iA=list(range(p0,p0+2)); iB=[p0+2]; iAB=[p0+3,p0+4]
check('RCBD exactly one unit per cell',len(set(zip(b,t,u)))==len(b)==8*3*2); check('RCBD design full rank',np.linalg.matrix_rank(X)==X.shape[1]); check('RCBD df',len(b)-X.shape[1]==35)
for label,idx in [('A',iA),('B',iB),('AB',iAB)]:
    E,H,W=effect(X,Y,idx); close('RCBD '+label+' Wald equivalence',H,W); check('RCBD '+label+' rank bounded',np.linalg.matrix_rank(H,tol=1e-8)<=len(idx)); record('synthetic_RCBD_'+label,E,H,35)
# Sum of treatment effects and block decomposition in balanced complete block layout.
E,_=ss(X,Y); Eb,_=ss(X[:,:p0],Y); hparts=[effect(X,Y,idx)[1] for idx in (iA,iB,iAB)]
close('balanced treatment partition',sum(hparts),Eb-E)
close('balanced treatment A direct means',hparts[0],sum(sum(t==j)*np.outer(Y[t==j].mean(0)-Y.mean(0),Y[t==j].mean(0)-Y.mean(0)) for j in np.unique(t)))
# Unbalanced CRD factorial: type II excludes A:B from comparison, type III retains it.
keep=np.ones(len(t),bool); keep[[0,7,13,20,31]]=False
Y2=Y[keep]; A2=A[keep]; B2=B[keep]; AB2=AB[keep]; X2=np.column_stack([np.ones(len(Y2)),A2,B2,AB2]); E,H3,W=effect(X2,Y2,[1,2]); H2=ss(X2[:,[0,3]],Y2)[0]-ss(X2[:,:4],Y2)[0]
close('unbalanced III Wald equivalence',H3,W); check('unbalanced II and III differ',not np.allclose(H2,H3)); check('unbalanced all cells present',len(set(zip(t[keep],u[keep])))==6)
record('synthetic_CRD_unbalanced_II_A',E,H2,len(Y2)-X2.shape[1]); record('synthetic_CRD_unbalanced_III_A',E,H3,len(Y2)-X2.shape[1])
# Output reference fixtures with explicit synthetic provenance.
with (a.output/'agri_design_reference.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
with (a.output/'synthetic_RCBD.csv').open('w',newline='') as f:
    w=csv.writer(f); w.writerow(['unit','block','A','B','yield_sim','height_sim','biomass_sim']); w.writerows([i+1,int(b[i])+1,int(t[i])+1,int(u[i])+1,*Y[i]] for i in range(len(b)))
result={'scope':'independent Python matrix checks, not R execution or graphics validation','passed':sum(c['pass'] for c in checks),'total':len(checks),'checks':checks}
(a.output/'reference_results.json').write_text(json.dumps(result,indent=2)+'\n'); print(f"{result['passed']}/{result['total']} passed"); assert result['passed']==result['total']
