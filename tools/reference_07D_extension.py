"""Independent NumPy/SciPy mathematical reference. Does not execute R code.
Reproduce: python reference_07D_extension.py --output-dir .
"""
import argparse, json, csv
from pathlib import Path
import numpy as np
from scipy.linalg import eigh, helmert, cholesky, solve_triangular, null_space
from scipy.optimize import minimize_scalar
from scipy.stats import f, norm
parser=argparse.ArgumentParser();parser.add_argument('--output-dir',type=Path,default=Path('.'));args=parser.parse_args();out=args.output_dir;out.mkdir(parents=True,exist_ok=True)
rng=np.random.default_rng(7072026); checks=[]
def ck(name,ok):
    checks.append(dict(check=name,passed=bool(ok)))
    if not ok: raise AssertionError(name)
def eq(name,a,b,tol=1e-8): ck(name,np.allclose(a,b,rtol=tol,atol=tol))
def gram(x): return x.T@x

def he(Y,X,L):
    beta=np.linalg.lstsq(X,Y,rcond=None)[0]; E=gram(Y-X@beta); D=L@beta
    H=D.T@np.linalg.solve(L@np.linalg.solve(gram(X),L.T),D)
    return H,E,len(L),len(Y)-X.shape[1]
def crit(H,E):
    r=np.maximum(eigh(H,E,eigvals_only=True),0);return np.array([np.sum(r/(1+r)),np.exp(-np.log1p(r).sum()),r.sum(),r.max()])
def pillai(H,E,h,d):
    p=len(E);s=min(p,h);v=crit(H,E)[0];d1=s*(abs(p-h)+s);d2=s*(d-p+s);F=(d2/d1)*v/(s-v)
    return v,F,d1,d2,f.sf(F,d1,d2)
def sumcode(g):
    levels=np.unique(g); return np.vstack([np.eye(len(levels)-1),-np.ones((1,len(levels)-1))])[np.searchsorted(levels,g)]
def split_he(Y,A,bl):
    w,b,p=Y.shape; C=helmert(b,full=False); M=Y.sum(1)/np.sqrt(b);Z=np.einsum('kb,wbp->wkp',C,Y)
    Xa=np.column_stack((np.ones(w),sumcode(A))); a=Xa.shape[1]; Xw=np.column_stack((Xa,sumcode(bl))) if bl is not None else Xa
    ha=he(M,Xw,np.eye(Xw.shape[1])[1:a]); Xb=np.kron(np.eye(b-1),Xa);zz=Z.transpose(1,0,2).reshape(-1,p);ii=np.arange(0,len(Xb[0]),a);L=np.eye(len(Xb[0]));
    return {'A':ha,'B':he(zz,Xb,L[ii]),'A:B':he(zz,Xb,np.delete(L,ii,axis=0))}
# Balanced randomized complete-block split plot. Independent closed-form SSCP.
r,a,b,p=8,3,3,2;Y=rng.normal(size=(r,a,b,p));Y+=rng.normal(size=(r,a,1,p))*1.4;Y+=np.arange(a)[None,:,None,None]*np.array([1,.5]);Y+=np.arange(b)[None,None,:,None]*np.array([.6,1.2]);Y+=np.arange(a)[None,:,None,None]*np.arange(b)[None,None,:,None]*np.array([.2,-.3]);A=np.tile(np.arange(a),r);bl=np.repeat(np.arange(r),a);Yp=Y.reshape(r*a,b,p);hs=split_he(Yp,A,bl)
mu=Y.mean((0,1,2));ma=Y.mean((0,2));mb=Y.mean((0,1));mab=Y.mean(0);mra=Y.mean(2);mr=Y.mean((1,2));
HA=r*b*gram(ma-mu);HB=r*a*gram(mb-mu);HAB=r*gram((mab-ma[:,None]-mb[None,:]+mu).reshape(-1,p));EA=b*gram((mra-ma[None,:]-mr[:,None]+mu).reshape(-1,p));EB=gram((Y-mra[:,:,None]-mab[None,:]+ma[None,:,None]).reshape(-1,p));
for effect,H,E,hd,df in [('A',HA,EA,a-1,(r-1)*(a-1)),('B',HB,EB,b-1,a*(r-1)*(b-1)),('A:B',HAB,EB,(a-1)*(b-1),a*(r-1)*(b-1))]:
    h=hs[effect];eq(effect+' H closed form',h[0],H);eq(effect+' E closed form',h[1],E);ck(effect+' df',h[2:]==(hd,df));ck(effect+' valid Pillai',0<=pillai(*h)[-1]<=1)
T=gram(Y.reshape(-1,p)-mu);Hblock=a*b*gram(mr-mu);eq('split SSCP complete decomposition',T,HA+HB+HAB+EA+EB+Hblock)
M=Yp.mean(1)*np.sqrt(b);Z=np.einsum('kb,wbp->wkp',helmert(b,full=False),Yp);eq('orthogonal transform energy',gram(Yp.reshape(-1,p)),gram(M)+gram(Z.reshape(-1,p)))
G=(EA/hs['A'][3]-EB/hs['B'][3])/b;eq('moments reconstruct mean stratum',EA/hs['A'][3],EB/hs['B'][3]+b*G)
# Repeated-profile MANOVA: transformed response columns, not row replicates.
X=np.column_stack((np.ones(r*a),sumcode(A),sumcode(bl)));Zwide=Z.reshape(r*a,-1);L=np.eye(X.shape[1]); hr={'between':he(M,X,L[1:a]),'time':he(Zwide,X,L[:1]),'between:time':he(Zwide,X,L[1:a])}
for nm,h in hr.items():
    ck(nm+' residual df',h[3]==14);ck(nm+' dimension',len(h[1])==(p if nm=='between' else p*(b-1)))
    ck(nm+' valid Pillai',0<=pillai(*h)[-1]<=1)
# Orthogonal basis change in time contrast space preserves multivariate criteria.
Q=np.array([[.6,-.8],[.8,.6]]);zw=Zwide@np.kron(Q,np.eye(p));eq('time basis invariant',crit(*hr['time'][:2]),crit(*he(zw,X,L[:1])[:2]));eq('interaction basis invariant',crit(*hr['between:time'][:2]),crit(*he(zw,X,L[1:a])[:2]));eq('repeated intercept Wald direct',hr['time'][0],len(Zwide)*gram(Zwide.mean(0)[None,:]))
# Split CRD balanced independent plots: compare to direct no-block fit.
hc=split_he(Yp,A,None);ck('CRD whole-plot df',hc['A'][3]==r*a-a);ck('CRD subplot df',hc['B'][3]==(r*a-a)*(b-1));eq('CRD whole H balanced',hc['A'][0],HA)
# Randomization and resampling unit invariants.
for k in range(20):
    ix=np.concatenate([rng.permutation(np.where(bl==j)[0]) for j in range(r)]);ck(f'A randomization preserves block {k}',np.array_equal(bl[ix],bl));eq(f'A randomization preserves profiles {k}',np.sort(Yp[ix].reshape(-1,p),axis=0),np.sort(Yp.reshape(-1,p),axis=0))
    py=np.stack([yy[rng.permutation(b)] for yy in Yp]);eq(f'B randomization preserves profile sums {k}',py.sum(1),Yp.sum(1))
    ix=np.concatenate([np.where(bl==j)[0] for j in rng.integers(0,r,r)]);ck(f'block bootstrap balance {k}',np.array_equal(np.bincount(A[ix]),[r]*a))
# GLS and REML; unequal cluster sizes. Dense versus cluster-wise inverse square root.
sizes=np.array([2,3,4,5,2,4,3,5,4,3,2,4,3,5,4,3]);cl=np.repeat(np.arange(len(sizes)),sizes);n=len(cl);X=np.column_stack((np.ones(n),np.repeat(np.arange(len(sizes))%2,sizes),rng.normal(size=n)));L=np.array([[0,1,0.]])
S=np.array([[1.,.35],[.35,1.5]]);rho=.8;beta=np.array([[1,.5],[.7,-.4],[.2,.1]]);Ymix=X@beta+rng.multivariate_normal(np.zeros(p),S,n)+rng.multivariate_normal(np.zeros(p),rho*S,len(sizes))[cl];ZZ=(cl[:,None]==cl[None,:]).astype(float)
def whiten(M,r):
    W=M.copy()
    for j,m in enumerate(sizes):
        ii=cl==j; W[ii]-=(1-1/np.sqrt(1+r*m))*M[ii].mean(0)
    return W
def dense(M,r): return solve_triangular(cholesky(np.eye(n)+r*ZZ,lower=True),M,lower=True)
def reml(Y,X,r,mode='fast'):
    fun=whiten if mode=='fast' else dense; Xw=fun(X,r);Yw=fun(Y,r); bh=np.linalg.lstsq(Xw,Yw,rcond=None)[0];df=n-X.shape[1];E=gram(Yw-Xw@bh); sig=E/df
    logV=np.log1p(r*sizes).sum() if mode=='fast' else np.linalg.slogdet(np.eye(n)+r*ZZ)[1]
    return p*(logV+np.linalg.slogdet(gram(Xw))[1])+df*np.linalg.slogdet(sig)[1],bh,sig
for val in [0,.1,.8,5,50]:
    eq(f'whitening crossproduct {val}',gram(whiten(X,val)),gram(dense(X,val)));eq(f'GLS H {val}',he(whiten(Ymix,val),whiten(X,val),L)[0],he(dense(Ymix,val),dense(X,val),L)[0]);eq(f'GLS E {val}',he(whiten(Ymix,val),whiten(X,val),L)[1],he(dense(Ymix,val),dense(X,val),L)[1]);eq(f'REML objective {val}',reml(Ymix,X,val)[0],reml(Ymix,X,val,'dense')[0])
def fit_ratio(Y,X,mode='fast'):
    grid=np.linspace(0,np.log1p(1e4),25); fun=lambda z: reml(Y,X,np.expm1(z),mode)[0];v=np.array([fun(z) for z in grid]); candidates=[grid[0],grid[-1],grid[v.argmin()]]
    for j in range(1,len(grid)-1):
        if v[j]<=v[j-1] and v[j]<=v[j+1]:candidates.append(minimize_scalar(fun,bounds=(grid[j-1],grid[j+1]),method='bounded',options={'xatol':1e-8}).x)
    for j in [0,len(grid)-2]: candidates.append(minimize_scalar(fun,bounds=(grid[j],grid[j+1]),method='bounded',options={'xatol':1e-8}).x)
    return np.expm1(min(candidates,key=fun))
rhat=fit_ratio(Ymix,X);rdense=fit_ratio(Ymix,X,'dense');eq('REML dense vs fast ratio',rhat,rdense,1e-5);ck('REML no worse than endpoints',reml(Ymix,X,rhat)[0]<=min(reml(Ymix,X,0)[0],reml(Ymix,X,1e4)[0])+1e-8)
K=null_space(L);X0=X@K;r0=fit_ratio(Ymix,X0);_,b0,S0=reml(Ymix,X0,r0);eq('restricted null contrast zero',L@K@b0,np.zeros((1,p)))
obs=crit(*he(whiten(Ymix,rhat),whiten(X,rhat),L)[:2])[0];draws=[];ratios=[]
for i in range(99):
    yy=X0@b0+rng.multivariate_normal(np.zeros(p),S0,n)+rng.multivariate_normal(np.zeros(p),r0*S0,len(sizes))[cl];rh=fit_ratio(yy,X);ratios.append(rh);draws.append(crit(*he(whiten(yy,rh),whiten(X,rh),L)[:2])[0])
pboot=(1+np.sum(np.array(draws)>=obs))/(len(draws)+1);ck('refitted null draws finite',np.all(np.isfinite(draws)));ck('refitted ratios vary',np.ptp(ratios)>0);ck('Monte Carlo correction',0.01<=pboot<=1)
# Modest null size experiment under a high whole-plot variance; compare correct and naive error.
N=1000;rej=np.zeros((N,3),bool);rawX=np.column_stack((np.ones(r*a*b),np.repeat(sumcode(A),b,axis=0),np.tile(sumcode(np.arange(b)),(r*a,1)),np.repeat(sumcode(bl),b,axis=0)))
# Naive full factorial fixed-effects model, independent row errors (incorrect).
rawX=np.column_stack((rawX,np.column_stack([rawX[:,i]*rawX[:,j] for i in range(1,a) for j in range(a,a+b-1)])));Ln=np.eye(rawX.shape[1])[1:a]
for i in range(N):
    yy=rng.multivariate_normal(np.zeros(p),S,(r*a,b))+rng.multivariate_normal(np.zeros(p),4*S,r*a)[:,None,:]
    hh=split_he(yy,A,bl);rej[i,0]=pillai(*hh['A'])[-1]<.05;rej[i,1]=pillai(*hh['B'])[-1]<.05;rej[i,2]=pillai(*he(yy.reshape(-1,p),rawX,Ln))[-1]<.05
# No hard acceptance assertion on stochastic rejection proportions; report uncertainty.
def wilson(k,n):
    z=norm.ppf(.975);ph=k/n;den=1+z*z/n;c=(ph+z*z/(2*n))/den;d=z*np.sqrt(ph*(1-ph)/n+z*z/(4*n*n))/den;return c-d,c+d
rows=[]
for j,label in enumerate(['split_A_correct','split_B_correct','naive_A_independent_rows']):
    k=int(rej[:,j].sum());lo,hi=wilson(k,N);rows.append(dict(method=label,replications=N,rejections=k,rate=k/N,wilson_lower=lo,wilson_upper=hi))
with (out/'null_size_reference.csv').open('w',newline='') as f0:
    w=csv.DictWriter(f0,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
with (out/'strata_reference.csv').open('w',newline='') as f0:
    w=csv.writer(f0);w.writerow(['design','effect','hypothesis_df','residual_df','response_dimension','Pillai','Wilks','HL','Roy','F','df1','df2','p_value'])
    for name,obj in [('split_RCBD',hs),('repeated_RCBD',hr),('split_CRD',hc)]:
        for nm,h in obj.items():w.writerow([name,nm,h[2],h[3],len(h[1]),*crit(*h[:2]),*pillai(*h)[1:]])
with (out/'synthetic_splitplot.csv').open('w',newline='') as f0:
    w=csv.writer(f0);w.writerow(['block','A','B','unit','y','v']);
    for j in range(r*a):
        for k in range(b):w.writerow([bl[j]+1,A[j]+1,k+1,j+1,*Yp[j,k]])
with (out/'synthetic_mixed.csv').open('w',newline='') as f0:
    w=csv.writer(f0);w.writerow(['cluster','intercept','treatment','covariate','y','v']);w.writerows(np.column_stack((cl+1,X,Ymix)))
with (out/'mixed_null_refits.csv').open('w',newline='') as f0:
    w=csv.writer(f0);w.writerow(['replicate','ratio','Pillai']);w.writerows(zip(range(1,len(draws)+1),ratios,draws))
# Three-stratum balanced split-split plot: independent closed-form marginal SSCPs.
rr,aa,bb,cc,pp=8,2,2,3,2
Y3=rng.normal(size=(rr,aa,bb,cc,pp))+rng.normal(size=(rr,aa,1,1,pp))*1.5+rng.normal(size=(rr,aa,bb,1,pp))*.8
Y3+=np.arange(aa)[None,:,None,None,None]*np.array([1.,.6])+np.arange(bb)[None,None,:,None,None]*np.array([.3,1.])
Y3+=np.arange(cc)[None,None,None,:,None]*np.array([.8,-.4])+np.arange(aa)[None,:,None,None,None]*np.arange(cc)[None,None,None,:,None]*np.array([.2,.5])
w3=rr*aa; A3=np.tile(np.arange(aa),rr); bl3=np.repeat(np.arange(rr),aa);P3=Y3.reshape(w3,bb,cc,pp)
mid=P3.sum(2)/np.sqrt(cc); h3=split_he(mid,A3,bl3)
# Low coordinates in subplot-major order; each row is a complete C contrast.
Plo=P3.transpose(1,0,2,3).reshape(w3*bb,cc,pp); AC=sumcode(np.tile(A3,bb)); BC=sumcode(np.repeat(np.arange(bb),w3)); ABC=np.column_stack([AC[:,i]*BC[:,j] for i in range(AC.shape[1]) for j in range(BC.shape[1])]);X0=np.column_stack((np.ones(len(Plo)),AC,BC,ABC));k3=X0.shape[1]
Z3=np.einsum('kb,wbp->wkp',helmert(cc,full=False),Plo);X3=np.kron(np.eye(cc-1),X0);Zmat=Z3.transpose(1,0,2).reshape(-1,pp);L3=np.eye(X3.shape[1]);ix3={'C':[0],'A:C':[1],'B:C':[2],'A:B:C':[3]}
for nm,inds in ix3.items():h3[nm]=he(Zmat,X3,L3[np.concatenate([np.array(inds)+j*k3 for j in range(cc-1)])])
mu3=Y3.mean((0,1,2,3)); mR=Y3.mean((1,2,3));mA=Y3.mean((0,2,3));mB=Y3.mean((0,1,3));mC=Y3.mean((0,1,2));mAB=Y3.mean((0,3));mAC=Y3.mean((0,2));mBC=Y3.mean((0,1));mABC=Y3.mean(0);mRA=Y3.mean((2,3));mRAB=Y3.mean(3)
HA3=rr*bb*cc*gram(mA-mu3);HB3=rr*aa*cc*gram(mB-mu3);HAB3=rr*cc*gram((mAB-mA[:,None]-mB[None,:]+mu3).reshape(-1,pp));HC3=rr*aa*bb*gram(mC-mu3);HAC3=rr*bb*gram((mAC-mA[:,None]-mC[None,:]+mu3).reshape(-1,pp));HBC3=rr*aa*gram((mBC-mB[:,None]-mC[None,:]+mu3).reshape(-1,pp));HABC3=rr*gram((mABC-mAB[:,:,None]-mAC[:,None,:]-mBC[None,:,:]+mA[:,None,None]+mB[None,:,None]+mC[None,None,:]-mu3).reshape(-1,pp))
EA3=bb*cc*gram((mRA-mR[:,None]-mA[None,:]+mu3).reshape(-1,pp));EB3=cc*gram((mRAB-mRA[:,:,None]-mAB[None,:,:]+mA[None,:,None]).reshape(-1,pp));EC3=gram((Y3-mRAB[:,:,:,None]-mABC[None,:,:,:]+mAB[None,:,:,None]).reshape(-1,pp))
for nm,H,E,hd,df in [('A',HA3,EA3,1,7),('B',HB3,EB3,1,14),('A:B',HAB3,EB3,1,14),('C',HC3,EC3,2,56),('A:C',HAC3,EC3,2,56),('B:C',HBC3,EC3,2,56),('A:B:C',HABC3,EC3,2,56)]:
    h=h3[nm];eq('split-split '+nm+' H',h[0],H);eq('split-split '+nm+' E',h[1],E);ck('split-split '+nm+' df',h[2:]==(hd,df));ck('split-split '+nm+' valid Pillai',0<=pillai(*h)[-1]<=1)
eq('split-split complete SSCP decomposition',gram(Y3.reshape(-1,pp)-mu3),HA3+HB3+HAB3+HC3+HAC3+HBC3+HABC3+EA3+EB3+EC3+aa*bb*cc*gram(mR-mu3))
SC=EC3/56;GB=(EB3/14-SC)/cc;GA=(EA3/7-EB3/14)/(bb*cc);eq('split-split moments middle',SC+cc*GB,EB3/14);eq('split-split moments whole',SC+cc*GB+bb*cc*GA,EA3/7)
for j in range(12):
    q=P3.copy(); jj=rng.integers(0,rr,rr); ix=np.concatenate([np.where(bl3==z)[0] for z in jj]);ck(f'split-split bootstrap balance {j}',np.array_equal(np.bincount(A3[ix]),[rr]*aa))
    for i in range(w3):q[i]=q[i,rng.permutation(bb)]
    eq(f'B permutes whole C profiles {j}',q.sum(1),P3.sum(1))
    q=P3.copy()
    for i in range(w3):
        for k in range(bb):q[i,k]=q[i,k,rng.permutation(cc)]
    eq(f'C preserves subplot sums {j}',q.sum(2),P3.sum(2))
with (out/'synthetic_splitsplit.csv').open('w',newline='') as f0:
    w=csv.writer(f0);w.writerow(['block','A','B','C','unit','subunit','y','v'])
    for i in range(w3):
        for j in range(bb):
            for k in range(cc):w.writerow([bl3[i]+1,A3[i]+1,j+1,k+1,i+1,i*bb+j+1,*P3[i,j,k]])
with (out/'strata_reference.csv').open('a',newline='') as f0:
    w=csv.writer(f0)
    for nm,h in h3.items():w.writerow(['split_split_RCBD',nm,h[2],h[3],len(h[1]),*crit(*h[:2]),*pillai(*h)[1:]])
# Repeated-measures null with explicitly nonspherical profile covariance.
# Profile contrasts have unequal variance, cross-time covariance and cross-response covariance.
Q=helmert(3,full=True); Sprof=np.diag([1.,2.,.3,4.,1.7,.5]); Sprof[0,3]=Sprof[3,0]=.25; Sprof[2,5]=Sprof[5,2]=.1
Cov=np.kron(Q.T,np.eye(2))@Sprof@np.kron(Q,np.eye(2)); R=1000; ktime=0; kint=0
Xrp=np.column_stack((np.ones(24),sumcode(np.repeat([0,1],12)))); Lrp=np.eye(2)
for i in range(R):
    raw=rng.multivariate_normal(np.zeros(6),Cov,24).reshape(24,3,2); z=np.einsum('kb,wbp->wkp',helmert(3,full=False),raw).reshape(24,4)
    ktime+=pillai(*he(z,Xrp,Lrp[:1]))[-1]<.05;kint+=pillai(*he(z,Xrp,Lrp[1:]))[-1]<.05
for label,kk in [('repeated_time_nonspherical',ktime),('repeated_interaction_nonspherical',kint)]:
    lo,hi=wilson(kk,R); rows.append(dict(method=label,replications=R,rejections=int(kk),rate=kk/R,wilson_lower=lo,wilson_upper=hi))
with (out/'null_size_reference.csv').open('w',newline='') as f0:
    w=csv.DictWriter(f0,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
res=dict(scope='Independent Python reference; not R execution or universal calibration',passed=sum(x['passed'] for x in checks),total=len(checks),checks=checks,mixed=dict(true_ratio=rho,estimated_ratio=rhat,dense_ratio=rdense,null_ratio=r0,Pillai=obs,B=len(draws),p_value=pboot),null_size=rows,seed=7072026)
(out/'reference_results.json').write_text(json.dumps(res,indent=2)+'\n');print(f"{res['passed']}/{res['total']} independent checks passed");print(res['mixed']);print(rows)
