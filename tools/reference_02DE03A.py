"""Independent numerical references. Does not execute R."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from sklearn.datasets import load_iris
p=argparse.ArgumentParser(); p.add_argument('--output',type=Path); args=p.parse_args(); results=[]
def check(phase,name,value): results.append(dict(phase=phase,check=name,passed=bool(value)))
def close(a,b): return np.allclose(a,b,rtol=1e-8,atol=1e-9)
def reg(S,method,lam=None,k=20):
    D=np.diag(S) if method=='shrinkage' else np.repeat(np.trace(S)/len(S),len(S))
    C=S/np.sqrt(np.outer(D,D)); lo,hi=np.linalg.eigvalsh(C)[[0,-1]]; lo=max(0,lo)
    delta=max(0,hi/k-lo); req=delta/(delta+1-1/k)
    a=max(req,min(.25,max(.01,len(S)/(len(S)+50)))) if lam is None else lam
    return (1-a)*S+a*np.diag(D),a,D
Y,g=load_iris(return_X_y=True); n=len(Y); X=np.column_stack([np.ones(n),g==1,g==2]); df=n-X.shape[1]
def res(M,Y):return Y-M@np.linalg.lstsq(M,Y,rcond=None)[0]
E=res(X,Y).T@res(X,Y); T=(Y-Y.mean(0)).T@(Y-Y.mean(0)); H=T-E; S=E/df
for method in ['ridge','shrinkage']:
    R,a,D=reg(S,method,.35)
    check('02D',method+' fixed lambda',a==.35 and close(R,.65*S+.35*np.diag(D)))
    check('02D',method+' precision',close(R@np.linalg.inv(R),np.eye(len(S))))
    Z=np.column_stack([Y,Y[:,2]]); SS=res(X,Z).T@res(X,Z)/df
    R,a,D=reg(SS,method)
    check('02D',method+' positive definite',min(np.linalg.eigvalsh(R))>0)
    check('02D',method+' target condition',np.linalg.cond(R/np.sqrt(np.outer(D,D)))<=20+1e-8)
    f=np.resize([1,2,3],n); Y2=np.repeat(Y,f,axis=0); X2=np.repeat(X,f,axis=0)
    w=np.sqrt(f)[:,None]; Rw=res(X*w,Y*w); R2=res(X2,Y2)
    check('02D',method+' frequency parity',close(reg(Rw.T@Rw/(sum(f)-3),method,.3)[0],reg(R2.T@R2/(sum(f)-3),method,.3)[0]))
# Native full-model and contrast identities via independent least squares / inverse.
check('02E','iris one-way roots',close(eigh(H,E,eigvals_only=True)[-2:],[.285391042623,32.191929198278]))
rng=np.random.default_rng(402); A=np.repeat(np.arange(3),20); B=np.tile(np.repeat(np.arange(2),10),3); block=np.tile(np.arange(10),6)
# Unbalanced sample with main effects and interaction
keep=np.ones(60,dtype=bool);keep[[0,5,20,33,55]]=False; A=A[keep]; B=B[keep]; block=block[keep]; N=len(A)
M=np.column_stack([np.ones(N),A==1,A==2,B==1,(A==1)&(B==1),(A==2)&(B==1)])
V=M@rng.normal(size=(6,4))+rng.normal(size=(N,4)); e=res(M,V); Ee=e.T@e; tv=V-V.mean(0); Tv=tv.T@tv; mfit=M@np.linalg.lstsq(M,V,rcond=None)[0]; Hm=(mfit-mfit.mean(0)).T@(mfit-mfit.mean(0));
check('02E','global closure',close(Tv,Hm+Ee))
for ty,hi,lo in [('II',[0,1,2,3],[0,3]),('III',list(range(6)),[0,3,4,5])]:
    Rhi=res(M[:,hi],V); Rlo=res(M[:,lo],V); eff=Rlo-Rhi; h=eff.T@eff
    check('02E',ty+' nested SSP difference',close(h,Rlo.T@Rlo-Rhi.T@Rhi))
    check('02E',ty+' PSD and rank',min(np.linalg.eigvalsh(h))>-1e-8 and np.linalg.matrix_rank(h,tol=1e-8)<=2)
    check('02E',ty+' full error not selected total',not close(Tv,h+Ee))
    if ty=='III':
        L=np.eye(6)[[1,2]]; beta=np.linalg.lstsq(M,V,rcond=None)[0]; C=L@beta; Vc=L@np.linalg.inv(M.T@M)@L.T; hc=C.T@np.linalg.solve(Vc,C)
        check('02E','contrast equals III',close(h,hc))
        J=np.array([[2.,1.],[1.,3.]]); L2=J@L; C=L2@beta; Vc=L2@np.linalg.inv(M.T@M)@L2.T
        check('02E','contrast row transformation invariance',close(h,C.T@np.linalg.solve(Vc,C)))
        ev,co=eigh(h,Ee); co=co[:,-2:]*np.sqrt(N-6)
        check('02E','term metric normalization',close(co.T@Ee@co/(N-6),np.eye(2)))
# coefficient standardization under scaling and fixed diagonal regularization
_,co=eigh(H,E); co=co[:,-2:]*np.sqrt(df)
scale=np.array([10.,.2,3.,2.]); D=np.diag(scale); _,c2=eigh(D@H@D,D@E@D); c2=c2[:,-2:]*np.sqrt(df)
for name,mat,div in [('pooled',E,df),('total',T,n-1)]:
    a=co*np.sqrt(np.diag(mat)/div)[:,None]; b=c2*np.sqrt(np.diag(D@mat@D)/div)[:,None]
    check('03A',name+' unit-equivariant magnitude',close(abs(a),abs(b)))
R,_,_=reg(S,'ridge',.4); _,cr=eigh(H,R*df); cr=cr[:,-2:]*np.sqrt(df)
obs=cr*np.sqrt(np.diag(S))[:,None]; fit=cr*np.sqrt(np.diag(R))[:,None]
check('03A','regularized observed versus fitted scaling differs',not close(obs,fit))
check('03A','signed estimates retain sign',np.all(np.sign(obs)==np.sign(cr)))
check('03A','raw coefficient magnitudes depend on units',not close(abs(co),abs(c2)))
check('03A','fitted metric coefficient normalization',close(cr.T@R@cr,np.eye(2)))
summary={'scope':'independent Python references, not execution of R','passed':sum(x['passed'] for x in results),'total':len(results),'checks':results}
print(f"{summary['passed']}/{summary['total']} passed")
for x in results: print(x['phase'], 'PASS' if x['passed'] else 'FAIL', x['check'])
if args.output: args.output.write_text(json.dumps(summary,indent=2)+'\n')
raise SystemExit(0 if summary['passed']==summary['total'] else 1)
