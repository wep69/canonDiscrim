"""Independent Python pilot, not R execution. ADEMP: known truth, Gaussian DGM, fixed seed."""
import numpy as np, scipy.linalg as la, scipy.stats as st, scipy.optimize as so, pandas as pd, time, json, os
from pathlib import Path
O=Path(os.environ.get('CDA_OUTPUT',Path(__file__).resolve().parent)); O.mkdir(exist_ok=True,parents=True)
rng=np.random.default_rng(705081); rows=[]; checks=[]
def check(name,v):
    checks.append(dict(test=name,passed=bool(v))); assert v,name
def near(name,a,b,tol=1e-7): check(name,np.allclose(a,b,rtol=tol,atol=tol))
def pillai(H,E,h,df):
    p=len(E); r=la.eigvalsh(H,E); s=min(p,h); v=sum(r/(1+r)); d1=s*(abs(p-h)+s); d2=s*(df-p+s); return st.f.sf((d2/d1)*v/(s-v),d1,d2)
def he(z):
    m=z.mean(0)-z.mean((0,1)); e=(z-z.mean(0)[None]-z.mean(1)[:,None]+z.mean((0,1))).reshape(-1,z.shape[-1]);return len(z)*m.T@m,e.T@e
def fitols(Y,X,L):
    b=la.lstsq(X,Y)[0]; e=Y-X@b; d=L@b; H=d.T@la.solve(L@la.solve(X.T@X,L.T),d); return H,e.T@e
for nb in [6,12]:
 for rho in [0.,2.]:
  for col in [.2,.9]:
   S=np.array([[1,col],[col,1]]); U=la.cholesky(S,lower=True); X=np.array([[1.,a,b,a*b]+[float(i==j) for j in range(1,nb)] for i in range(nb) for a in [-1,1] for b in [-1,1]]); L=np.eye(X.shape[1])[1:2]
   for effect in [0.,.7]:
    for rep in range(300):
     y=(rng.normal(size=(nb,2,1,2))@U.T)*np.sqrt(rho)+rng.normal(size=(nb,2,2,2))@U.T+np.array([-1.,1.])[None,:,None,None]*effect*np.array([1.,.3]); H,E=he(y.mean(2)*np.sqrt(2)); p=pillai(H,E,1,nb-1); hn,en=fitols(y.reshape(-1,2),X,L); pn=pillai(hn,en,1,len(X)-X.shape[1]); rows.append(dict(family='splitplot',n=nb,dependence=rho,collinearity=col,effect=effect,rep=rep,correct=p,naive=pn))
for n in [16,32]:
 for effect in [0.,.5]:
  S=np.array([[1,.6,.2],[.6,1.5,.4],[.2,.4,2.]]); C=la.null_space(np.ones((1,3))); X=np.c_[np.ones(n),np.repeat([-1,1],n//2)]; L=np.array([[0,1.]])
  for rep in range(400):
   y=rng.multivariate_normal(np.zeros(3),S,size=n)+effect*X[:,1,None]*np.array([0,1,2]); H,E=fitols(y@C,X,L); rows.append(dict(family='repeated_interaction',n=n,dependence=np.nan,collinearity=np.nan,effect=effect,rep=rep,correct=pillai(H,E,1,n-2),naive=np.nan))
df=pd.DataFrame(rows); df.to_csv(O/'simulation_raw.csv',index=False); summaries=[]
for keys,d in df.groupby(['family','n','dependence','collinearity','effect'],dropna=False):
 for method in ['correct','naive']:
  v=d[method].dropna(); N=len(v)
  if N:
   r=(v<.05).mean(); summaries.append(dict(zip(['family','n','dependence','collinearity','effect'],keys),method=method,N=N,rejection=r,MCSE=np.sqrt(r*(1-r)/N)))
pd.DataFrame(summaries).to_csv(O/'simulation_summary.csv',index=False)
check('p values finite',df.correct.between(0,1).all()); check('complete outer replicates',len(df)==6400)
S=np.array([[1,.5],[.5,1]]); d=np.array([1.,.35]); a=la.solve(S,d); truth=a*d/(a@d); covrows=[]
def drc(z):
 H,E=he(z); v,A=la.eigh(H,E); a=A[:,-1]; return a*(E@a)/(a@E@a)
for n in [8,20]:
 for rep in range(100):
  z=rng.multivariate_normal(np.zeros(2),S,size=(n,2))+np.array([-.5,.5])[None,:,None]*d; est=drc(z); draws=[]; failed=0
  for k in range(199):
   try: draws.append(drc(z[rng.integers(0,n,n)]))
   except (ValueError,la.LinAlgError): failed+=1
  lo,hi=np.quantile(draws,[.025,.975],axis=0)
  for j in range(2): covrows.append(dict(n=n,rep=rep,variable=j+1,truth=truth[j],estimate=est[j],lower=lo[j],upper=hi[j],valid=len(draws),failed=failed,covered=lo[j]<=truth[j]<=hi[j],top_correct=np.argmax(est)==np.argmax(truth)))
covdf=pd.DataFrame(covrows); covdf.to_csv(O/'coverage_raw.csv',index=False); cr=[]
for (n,j),t in covdf.groupby(['n','variable']):
 r=t.covered.mean(); cr.append(dict(n=n,variable=j,N=len(t),coverage=r,MCSE=np.sqrt(r*(1-r)/len(t)),bias=(t.estimate-t.truth).mean(),RMSE=np.sqrt(np.mean((t.estimate-t.truth)**2)),width=np.mean(t.upper-t.lower),top_correct=t.top_correct.mean(),mean_valid=t.valid.mean()))
pd.DataFrame(cr).to_csv(O/'coverage_summary.csv',index=False)
mr=[]; G0=np.array([[.6,.1],[.1,1.]]); G1=np.array([[1.,.35],[.35,.45]])
for nc in [8,16]:
 n=nc*3; cl=np.repeat(np.arange(nc),3); X=np.c_[np.ones(n),cl>=nc/2,np.tile([-1.,0,1],nc)]; Q=la.null_space(X.T); K=(cl[:,None]==cl)*1.; Kp=Q.T@K@Q; D=np.kron(np.eye(2),X); V=np.kron(G0,np.eye(n))+np.kron(G1,K); U=la.cholesky(V,lower=True); C=la.inv(D.T@la.cho_solve((U,True),D)); J=np.kron(np.eye(2),np.array([[0,1,0]])); vc=J@C@J.T
 for rep in range(20):
  start=time.perf_counter(); y=U@rng.normal(size=2*n); z=(Q.T@y.reshape(n,2,order='F')).ravel(order='F')
  def unpack(t):
   return [a@a.T for a in [np.array([[np.exp(t[k]),0],[t[k+1],np.exp(t[k+2])]]) for k in [0,3]]]
  def obj(t):
   try:
    a,b=unpack(t); M=np.kron(a,np.eye(Q.shape[1]))+np.kron(b,Kp); R=la.cholesky(M,lower=True); v=la.solve_triangular(R,z,lower=True); return np.log(R.diagonal()).sum()+v@v/2
   except (ValueError,la.LinAlgError): return 1e100
  opt=so.minimize(obj,[-.1,0,-.1,-.5,0,-.5],method='L-BFGS-B',bounds=[(-9,4),(-12,12),(-9,4)]*2,options={'maxiter':300,'ftol':1e-9}); row=dict(n_clusters=nc,rep=rep,valid=bool(opt.success),seconds=time.perf_counter()-start,reason=str(opt.message))
  if opt.success:
   a,b=unpack(opt.x); Vh=np.kron(a,np.eye(n))+np.kron(b,K); uh=la.cholesky(Vh,lower=True); cb=la.inv(D.T@la.cho_solve((uh,True),D)); bh=cb@D.T@la.cho_solve((uh,True),y); dh=J@bh; w=dh@la.solve(J@cb@J.T,dh); row.update(wald_p=st.chi2.sf(w,2),residual_frob=np.linalg.norm(a-G0),random_frob=np.linalg.norm(b-G1),residual_min=la.eigvalsh(a).min(),random_min=la.eigvalsh(b).min(),boundary=(np.min(la.eigvalsh(b))<1e-6))
  delta=J@C@D.T@la.cho_solve((U,True),y); row['oracle_p']=st.chi2.sf(delta@la.solve(vc,delta),2); mr.append(row)
m=pd.DataFrame(mr);m.to_csv(O/'reml_pilot.csv',index=False)
bench=[]
for n,p in [(60,4),(30,80),(36,600),(30,2000)]:
 for lam in [.05,.4,1.]:
  Y=rng.normal(size=(n,p)); g=np.repeat(np.arange(3),n//3); Y[:n//3,:3]+=1; Z=(Y-Y.mean(0))/Y.std(0,ddof=1); M=np.array([Z[g==i].mean(0) for i in range(3)]); W=Z-M[g]; h=M*np.sqrt(n/3); df=n-3; ridge=lam*np.sum(W**2)/(df*p); start=time.perf_counter(); _,s,Vt=la.svd(W,full_matrices=False); V=Vt.T; B=h.T/np.sqrt(df); P=V.T@B; U=V@(P/(((1-lam)*s**2/df+ridge)[:,None]))+(B-V@P)/ridge; r,Q=la.eigh((B.T@U+U.T@B)/2); r=r[-2:][::-1]; A=(U@Q[:,-2:][:,::-1])/np.sqrt(r); SA=(1-lam)*W.T@(W@A)/df+ridge*A; HA=B@(B.T@A); err=np.max(abs(HA-SA*r))/np.max(abs(HA)); norm=np.max(abs(A.T@SA-np.eye(2))); check(f'eigen residual {n} {p} {lam}',err<1e-7); check(f'normalization {n} {p} {lam}',norm<1e-7)
  if p<=80: near(f'dense roots {n} {p} {lam}',r,la.eigvalsh(B@B.T,(1-lam)*W.T@W/df+ridge*np.eye(p))[-2:][::-1]);
  bench.append(dict(n=n,p=p,lambda_=lam,root1=r[0],root2=r[1],normalization_error=norm,eigen_residual=err,seconds=time.perf_counter()-start,dense_covariance_bytes=8*p*p,thin_basis_bytes=8*p*min(n,p)))
pd.DataFrame(bench).to_csv(O/'highdim_reference.csv',index=False)
result=dict(scope='Independent Python pilot; not R package execution',seed=705081,checks=checks,passed=sum(c['passed'] for c in checks),total=len(checks),outer_experiments=len(df) if isinstance(df,pd.DataFrame) else len(rows),coverage_experiments=200,bootstrap_attempts=39800,reml_attempts=len(m),reml_converged=int(m.valid.sum()),highdim_cases=len(bench))
(O/'reference_results.json').write_text(json.dumps(result,indent=2)); print(json.dumps({k:v for k,v in result.items() if k!='checks'},indent=2))
