"""Independent NumPy/SciPy references for 07B-D, not R execution."""
import argparse,csv,json,itertools
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from scipy.stats import f
from sklearn.datasets import load_iris
parser=argparse.ArgumentParser(); parser.add_argument('--output',type=Path,required=True); args=parser.parse_args(); out=args.output; out.mkdir(parents=True,exist_ok=True)
checks=[]; rows=[]; tests=[]; rng=np.random.default_rng(7024)
def check(name,ok): checks.append(dict(name=name,passed=bool(ok)))
def close(name,a,b): check(name,np.allclose(a,b,rtol=1e-9,atol=1e-9))
def fit(X,Y):
    Q,R=np.linalg.qr(X,mode='reduced'); beta=np.linalg.solve(R,Q.T@Y); e=Y-X@beta; return beta,e.T@e,np.linalg.solve(R,np.eye(R.shape[0]))@np.linalg.solve(R,np.eye(R.shape[0])).T
def contrast(C,G,beta,V):
    L=C@G; M=L@beta; return M.T@np.linalg.solve(L@V@L.T,M)
def criteria(H,E):
    roots=np.maximum(eigh(H,E,eigvals_only=True),0); return np.array([sum(roots/(1+roots)),sum(np.log1p(roots)),sum(roots),max(roots)])
def pillai(H,E,h,df):
    p=E.shape[0]; s=min(h,p); v=criteria(H,E)[0]; a=s*(abs(p-h)+s); b=s*(df-p+s); F=(b/a)*v/(s-v); return v,F,a,b,f.sf(F,a,b)
def export_means(label,mu,V,E,df):
    for i,j in itertools.product(range(mu.shape[0]),range(mu.shape[1])):
        rows.append(dict(design=label,cell=i+1,response=j+1,mean=mu[i,j],se=np.sqrt(V[i,i]*E[j,j]/df)))
Y,g=load_iris(return_X_y=True); X=np.eye(3)[g]; beta,E,V=fit(X,Y); G=np.eye(3); mu=G@beta; W=G@V@G.T
close('Iris means',mu,np.vstack([Y[g==i].mean(0) for i in range(3)])); close('Iris mean covariance',W,np.eye(3)/50)
C=np.array([[1,-1,0],[0,1,-1]])
H=contrast(C,G,beta,V); H0=(Y-Y.mean(0)).T@(Y-Y.mean(0))-E
close('joint pairwise contrasts equal overall H',H,H0); close('contrast row scaling invariant',contrast(7*C,G,beta,V),H)
close('contrast row basis invariant',contrast(np.array([[2,1],[1,3]])@C,G,beta,V),H)
c=C[:1]; delta=c@mu; close('single contrast direct formula',contrast(c,G,beta,V),delta.T@delta/(c@W@c.T)[0,0])
dose=np.array([0.,2.,5.]); P=np.linalg.qr(np.column_stack([np.ones(3),dose,dose**2]))[0][:,1:]; close('actual dose polynomial orthogonal',P.T@P,np.eye(2)); close('polynomials zero sum',P.sum(0),np.zeros(2)); close('linear polynomial proportional to centered actual dose',abs(np.corrcoef(P[:,0],dose)[0,1]),1); close('joint polynomial hypothesis',contrast(P.T,G,beta,V),H)
val,F,a,b,pv=pillai(H,E,2,147); close('Iris Pillai expected',val,1.191898825041463); check('Iris F matches rounded documented result',abs(F-53.47)<.02); check('Iris df',a==8 and b==290); check('Iris p positive',0<pv<1e-30)
tests.append(dict(design='Iris_CRD',method='Pillai_F',statistic=val,F=F,df1=a,df2=b,p=pv,B=0))
export_means('Iris_CRD',mu,W,E,147)
# Complete blocks: treatment cells coded by 6 cell indicators plus 7 nuisance block indicators.
nb=8; k=6; n=nb*k; block=np.repeat(np.arange(nb),k); tr=np.tile(np.arange(k),nb); A=tr//2; B=tr%2
X=np.column_stack([np.eye(k)[tr],np.eye(nb)[block,1:]]); X0=np.eye(nb)[block]; Y=rng.normal(size=(n,3))+np.eye(k)[tr]@rng.normal(size=(k,3))+X0@rng.normal(size=(nb,3))
beta,E,V=fit(X,Y); E0=fit(X0,Y)[1]; H=E0-E; df=n-X.shape[1]; G=np.column_stack([np.eye(k),np.full((k,nb-1),1/nb)]); mu=G@beta; W=G@V@G.T
close('RCBD equal-block means',mu,np.vstack([Y[tr==i].mean(0) for i in range(k)])); close('RCBD cell covariance multiplier',W,np.eye(k)/nb)
M=np.kron(np.eye(3),np.ones((1,2))/2); close('RCBD marginal covariance',M@W@M.T,np.eye(3)/(2*nb)); close('RCBD marginal means',M@mu,np.vstack([Y[A==i].mean(0) for i in range(3)]))
close('RCBD global contrast',contrast(np.eye(k)[1:]-np.eye(k)[0],G,beta,V),H)
root,vec=eigh(H,E); direction=vec[:,::-1]; cent=(mu-Y.mean(0))@direction; close('adjusted centroid projection',cent,np.vstack([(Y[tr==i]-Y.mean(0)).mean(0)@direction for i in range(k)])); close('balanced centroid average at origin',cent.mean(0),np.zeros(3))
export_means('synthetic_RCBD',mu,W,E,df); export_means('synthetic_RCBD_A_margin',M@mu,M@W@M.T,E,df)
# Unbalanced factorial CRD: equal-cell marginal differs from frequency-weighted marginal.
keep=np.ones(n,bool); keep[[0,1,6,12,25]]=False; Xu=np.eye(k)[tr[keep]]; Yu=Y[keep]; bu,Eu,Vu=fit(Xu,Yu); equal=M@bu; weighted=np.vstack([Yu[A[keep]==i].mean(0) for i in range(3)])
check('unbalanced marginal differs from raw pooled group mean',not np.allclose(equal,weighted)); close('unbalanced covariance',Vu,np.diag(1/np.bincount(tr[keep],minlength=k))); export_means('synthetic_unbalanced_CRD_A_margin',equal,M@Vu@M.T,Eu,len(Yu)-k)
# Null matrix simulation, congruence invariance, and complete block permutation.
obs=criteria(H,E); Q=np.array([[1,.5,0],[0,2,1],[0,0,3]])
close('all four statistics invariant to nonsingular response transform',criteria(Q.T@H@Q,Q.T@E@Q),obs)
Bsim=499; draws=[]; perm=[]
for i in range(Bsim):
    Z=rng.normal(size=(k-1,3)); R=rng.normal(size=(df,3)); hh=Z.T@Z; ee=R.T@R
    draws.append(criteria(hh,ee));
    ix=np.concatenate([rng.permutation(np.flatnonzero(block==j)) for j in range(nb)]); yp=Y[ix]; ep=fit(X,yp)[1]; hp=fit(X0,yp)[1]-ep; perm.append(criteria(hp,ep))
    if i==0:
        close('Gaussian null congruence invariance',criteria(Q.T@hh@Q,Q.T@ee@Q),draws[-1]); check('permutation preserves block membership',np.array_equal(block[ix],block)); close('permutation preserves block-only residual',fit(X0,yp)[1],E0)
for label,arr in [('Gaussian_Wishart',np.asarray(draws)),('RCBD_global_randomization',np.asarray(perm))]:
    check(label+' finite draws',np.isfinite(arr).all()); check(label+' nonnegative draws',(arr>=0).all()); check(label+' Pillai bound',(arr[:,0]<min(k-1,3)).all())
    for j,nm in enumerate(['Pillai','Wilks_neglog','Hotelling-Lawley','Roy']):
        hits=np.count_nonzero(arr[:,j]>=obs[j]-1e-10*max(1,abs(obs[j]))); p=(1+hits)/(Bsim+1); check(label+' '+nm+' p bound',1/(Bsim+1)<=p<=1); tests.append(dict(design='synthetic_RCBD',method=label,statistic=nm,F='',df1='',df2='',p=p,B=Bsim))
# rank-one classical formula against Hotelling's exact F transformation.
Hr=contrast(np.eye(k)[[0]]-np.eye(k)[[1]],G,beta,V); v,F,a,b,p=pillai(Hr,E,1,df); lam=criteria(Hr,E)[3]; close('rank-one exact Hotelling F',F,(df-3+1)/3*lam); check('rank-one degrees of freedom',a==3 and b==df-3+1)
for name,data in [('agri_means_reference.csv',rows),('agri_inference_reference.csv',tests)]:
    with (out/name).open('w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
with (out/'synthetic_RCBD_07BCD.csv').open('w',newline='') as h:
    w=csv.writer(h);w.writerow(['unit','block','A','B','y1_sim','y2_sim','y3_sim']);w.writerows([i+1,block[i]+1,A[i]+1,B[i]+1,*Y[i]] for i in range(n))
result=dict(scope='Independent numerical reference only; not R runtime or calibration study',passed=sum(c['passed'] for c in checks),total=len(checks),checks=checks)
(out/'reference_results.json').write_text(json.dumps(result,indent=2)+'\n'); print(f"{result['passed']}/{result['total']} passed"); print([c for c in checks if not c['passed']]); assert result['passed']==result['total']
