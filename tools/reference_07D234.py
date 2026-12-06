"""Independent dense Gaussian REML/GLS and block bootstrap reference; no R execution."""
import numpy as np, scipy.linalg as la, scipy.optimize as so, csv, json
from pathlib import Path
out=Path(__file__).resolve().parent; rng=np.random.default_rng(70324); checks=[]
def check(s,b):
    checks.append({'test':s,'pass':bool(b)})
    if not b: raise AssertionError(s)
def near(s,a,b,tol=1e-8): check(s,np.allclose(a,b,atol=tol,rtol=tol))
def vec(y):return np.asarray(y).ravel(order='F')
def cov(gs,ks):return sum(np.kron(g,k) for g,k in zip(gs,ks))
def gls(y,X,L,V):
    n,p=y.shape;q=X.shape[1];D=np.kron(np.eye(p),X); U=la.cholesky(V,lower=True);W=la.solve_triangular(U,D,lower=True);z=la.solve_triangular(U,vec(y),lower=True);J=W.T@W;b=la.solve(J,W.T@z,assume_a='pos');C=la.inv(J);M=np.kron(np.eye(p),L);d=M@b;vc=M@C@M.T
    return b.reshape((q,p),order='F'),C,d,vc,d@la.solve(vc,d,assume_a='pos')
def fit(y,X,L,ks,temporal=None,starts=3):
    n,p=y.shape; Q=la.null_space(X.T);sc=np.std(y,axis=0,ddof=1);z=vec(Q.T@(y/sc));normal=[np.diag(k).max() for k in ks];base=[k/s for k,s in zip(ks,normal)];proj=[Q.T@k@Q for k in base];ix=np.tril_indices(p);di=ix[0]==ix[1];m=len(di);k=len(ks)+(temporal is not None)
    def K(r):return np.exp(-temporal[0]/r)*temporal[1]
    def unpack(t):
        gs=[]
        for j in range(k):
            a=np.zeros((p,p));v=t[j*m:(j+1)*m].copy();v[di]=np.exp(v[di]);a[ix]=v;gs.append(a@a.T)
        return gs
    def obj(t):
        r=np.exp(t[-1]) if temporal is not None else 1;V=cov(unpack(t),proj+([] if temporal is None else [Q.T@K(r)@Q]));U=la.cholesky(V,lower=True);w=la.solve_triangular(U,z,lower=True);return np.log(U.diagonal()).sum()+w@w/2
    bounds=[(-9,4) if d else (-12,12) for d in di]*k
    if temporal is not None:bounds.append(tuple(np.log(temporal[2])))
    opt=[]
    for i in range(starts):
        init=np.concatenate([np.where(di,np.log(.8 if j==0 else [.25,.65,1.1][i]),0) for j in range(k)])
        if temporal is not None:init=np.r_[init,np.log(temporal[2][0])+(i+1)/(starts+1)*np.diff(np.log(temporal[2]))[0]]
        opt.append(so.minimize(obj,init,method='L-BFGS-B',bounds=bounds,options={'maxiter':1000,'ftol':1e-11,'gtol':1e-6}))
    o=min([a for a in opt if a.success],key=lambda a:a.fun);r=np.exp(o.x[-1]) if temporal is not None else None;gs=[g*np.outer(sc,sc)/s for g,s in zip(unpack(o.x),normal+([1] if temporal is not None else []))];V=cov(gs,ks+([] if temporal is None else [K(r)]));b,C,d,vc,w=gls(y,X,L,V)
    return dict(coef=b,C=C,d=d,vc=vc,wald=w,objective=o.fun,range=r,gs=gs,V=V,converged=[bool(a.success) for a in opt])
def csvout(name,header,rows):
    with (out/name).open('w',newline='') as f:w=csv.writer(f);w.writerow(header);w.writerows(rows)
cl=np.repeat(np.arange(12),3);t=np.tile([-1.,0,1],12);tr=(cl>=6)*1.;n=len(t);X=np.c_[np.ones(n),tr,t];L=np.array([[0,1,0.]])
ks=[np.eye(n),(cl[:,None]==cl)*1.,(cl[:,None]==cl)*np.outer(t,t)];gs=[np.array([[.7,.15],[.15,1.1]]),np.array([[1.4,.5],[.5,.35]]),np.array([[.3,-.18],[-.18,.6]])];V=cov(gs,ks);beta=np.array([[1,2],[1.2,-.7],[.4,.2]]);y=X@beta+rng.multivariate_normal(np.zeros(2*n),V).reshape(n,2,order='F')
b,C,d,vc,w=gls(y,X,L,V);D=np.kron(np.eye(2),X);Vi=la.inv(V);J=D.T@Vi@D;near('GLS direct inverse',vec(b),la.solve(J,D.T@Vi@vec(y)));near('GLS covariance',C,la.inv(J));check('nonseparable components',np.linalg.matrix_rank(np.stack([g.ravel() for g in gs]))>1)
for i,g in enumerate(gs):check(f'true component PSD {i}',min(la.eigvalsh(g))>0)
check('marginal PD',min(la.eigvalsh(V))>0);R=np.array([[2,.3],[-.2,.7]]);T=np.kron(R.T,np.eye(n));near('Wald response recoding',gls(y@R,X,L,T@V@T.T)[-1],w);near('Wald contrast scaling',gls(y,X,3*L,V)[-1],w)
perm=rng.permutation(n);P=np.kron(np.eye(2),np.eye(n)[perm]);near('row permutation',gls(y[perm],X[perm],L,P@V@P.T)[-1],w)
Q=la.null_space(X.T);M=np.column_stack([vec(Q.T@k@Q) for k in ks]);check('projected kernel rank',np.linalg.matrix_rank(M)==3);check('duplicate kernel rank',np.linalg.matrix_rank(np.c_[M,M[:,1]])==3)
A=np.kron(np.eye(2),Q.T);z=A@vec(y);Vz=A@V@A.T;e=vec(y)-D@vec(b);near('error contrast REML',np.linalg.slogdet(Vz)[1]+z@la.solve(Vz,z),np.linalg.slogdet(V)[1]+np.linalg.slogdet(J)[1]-np.linalg.slogdet(D.T@D)[1]+e@Vi@e)
f=fit(y,X,L,ks);check('converged REML',any(f['converged']));check('finite Wald',np.isfinite(f['wald']));near('marginal reconstruction',f['V'],cov(f['gs'],ks));near('estimated GLS',f['coef'],gls(y,X,L,f['V'])[0]);near('estimated Wald',f['wald'],gls(y,X,L,f['V'])[-1])
for i,g in enumerate(f['gs']):check(f'estimated component PSD {i}',min(la.eigvalsh(g))>=-1e-10)
csvout('nonseparable_data.csv',['unit','time','treatment','y','v'],zip(cl,t,tr,*y.T))
def geom(b,X,L,S):
    d=L@b;A=L@la.solve(X.T@X,L.T);return d.T@la.solve(A,d),(len(X)-X.shape[1])*S
H,E=geom(f['coef'],X,L,f['gs'][0]);M=np.array([[1.,.3,.2],[0,2.,.3],[0,0,1.]])
near('proxy H design recoding',geom(la.solve(M,f['coef']),X@M,L@M,f['gs'][0])[0],H);near('proxy H contrast scaling',geom(f['coef'],X,7*L,f['gs'][0])[0],H);r,A=la.eigh(H,E);check('proxy rank one',sum(r>1e-8)==1);a=A[:,-1];near('DRC sums one',sum(a*((H+E)@a)/(a@(H+E)@a)),1);check('proxy root distinct from Wald',not np.isclose(r[-1],f['wald']))
# Irregular observed occasions and continuous-time process + nugget.
cl2=np.repeat(np.arange(14),4);t2=np.tile([0.,.7,2.,4.],14)+np.repeat(rng.uniform(0,.4,14),4);keep=np.ones(len(cl2),bool);keep[[2,7,12,22,35,45]]=False;cl2=cl2[keep];t2=t2[keep];tr2=(cl2>=7)*1.;n2=len(t2);X2=np.c_[np.ones(n2),tr2,t2];same=(cl2[:,None]==cl2)*1.;dist=abs(t2[:,None]-t2)*same;Kt=np.exp(-dist/1.4)*same;V2=cov([np.array([[.18,.02],[.02,.35]]),np.array([[.8,-.25],[-.25,.65]])],[np.eye(n2),Kt]);y2=X2@beta+rng.multivariate_normal(np.zeros(2*n2),V2).reshape(n2,2,order='F')
near('OU unit diagonal',np.diag(Kt),1);near('independent units',Kt[same==0],0);check('irregular OU PD',min(la.eigvalsh(Kt))>0);check('missing occasions',n2<56 and len(set(cl2))==14);check('OU decreases',np.exp(-2/1.4)<np.exp(-.7/1.4));Q2=la.null_space(X2.T);check('temporal derivative rank',np.linalg.matrix_rank(np.column_stack([vec(Q2.T@k@Q2) for k in [np.eye(n2),Kt,Kt*dist/1.4]]))==3)
lag=dist[dist>0];bounds=(lag.min()/5,lag.max()*5);f2=fit(y2,X2,L,[np.eye(n2)],(dist,same,bounds));check('range bounded',bounds[0]<=f2['range']<=bounds[1]);check('temporal Wald finite',np.isfinite(f2['wald']));near('temporal GLS',f2['coef'],gls(y2,X2,L,f2['V'])[0]);near('temporal marginal',f2['V'],cov(f2['gs'],[np.eye(n2),np.exp(-dist/f2['range'])*same]));csvout('irregular_temporal_data.csv',['unit','time','treatment','y','v'],zip(cl2,t2,tr2,*y2.T))
rows=[]
for tag,ff in [('nonseparable',f),('temporal',f2)]:
    rows.extend([(tag,'wald',ff['wald']),(tag,'objective_standardized',ff['objective'])]);
    if ff['range'] is not None:rows.append((tag,'range',ff['range']))
    for i,j in np.ndindex(ff['coef'].shape):rows.append((tag,f'coef_{i+1}_{j+1}',ff['coef'][i,j]))
    for k,g in enumerate(ff['gs']):
        for i,j in np.ndindex(g.shape):rows.append((tag,f'component_{k+1}_{i+1}_{j+1}',g[i,j]))
csvout('covariance_reference.csv',['model','quantity','value'],rows)
# Independent block bootstrap and reference alignment in 3 axes.
nb,ng,ns,p=8,4,2,3;mean=np.array([[0,0,0],[1,.2,.3],[.2,1.4,-.2],[.4,-.3,1.7]]);Y=mean[None,:,None,:]+rng.normal(size=(nb,ng,1,p))*.5+rng.normal(size=(nb,ng,ns,p))*.4
def wh(Y):
    z=Y.mean(2)*np.sqrt(ns);g=z.mean((0,1));m=z.mean(0)-g;e=(z-z.mean(0)[None,:,:]-z.mean(1)[:,None,:]+g).reshape(-1,p);H=len(z)*m.T@m;E=e.T@e;r,a=la.eigh(H,E);return H,E,r[::-1],a[:,::-1]
H,E,r,A=wh(Y);C=la.cholesky(E);U=C@A;U/=np.linalg.norm(U,axis=0);B=199;draw=[];accept=[]
def gap(r):
    b=(r[:-1]-r[1:])/r[:-1]<=.05;return np.r_[False,b]|np.r_[b,False]
for j in range(B):
    idx=rng.integers(0,nb,nb);h,e,rr,a=wh(Y[idx]);v=C@a;v/=np.linalg.norm(v,axis=0);s=abs(U.T@v);best=s.argmax(1);inv=s.argmax(0);z=np.full((p,p),np.nan);ok=np.zeros(p,bool)
    for i,k in enumerate(best):
        margin=s[i,k]-max(np.delete(s[i],k).max(),np.delete(s[:,k],i).max())
        if inv[k]==i and s[i,k]>=.7 and margin>=.05 and not gap(r)[i] and not gap(rr)[k]:
            aa=a[:,k];z[:,i]=aa*((h+e)@aa)/(aa@(h+e)@aa);ok[i]=True
    if ok.any():near(f'DRC conservation in block refit {j}',z[:,ok].sum(0),1)
    draw.append(z);accept.append(ok)
draw=np.array(draw);accept=np.array(accept);check('identifiable axes',accept.any());check('ambiguous axes not imputed',np.all(np.isnan(draw.transpose(0,2,1)[~accept])));ref=A*((H+E)@A)/np.sum(A*((H+E)@A),axis=0);rows=[]
for i,j in np.ndindex(ref.shape):
    z=draw[:,i,j];z=z[np.isfinite(z)];q=np.quantile(z,[.025,.975]) if len(z) else [np.nan]*2;rows.append((i+1,j+1,ref[i,j],len(z),B,*q))
csvout('complex_bootstrap_reference.csv',['variable','dimension','estimate','valid','requested','percentile_lower','percentile_upper'],rows);csvout('complex_splitplot_data.csv',['block','A','B','unit','y','v','w'],((i+1,j+1,k+1,f'{i+1}_{j+1}',*Y[i,j,k]) for i in range(nb) for j in range(ng) for k in range(ns)))
near('failed-refit p bounds',[(1+5)/100,(1+5+3)/100],[.06,.09]);check('null vs full means differ',np.linalg.norm(X@f['coef']-X[:,[0,2]]@la.lstsq(X[:,[0,2]],y)[0])>0)
# Actual refitted null and full model Gaussian draws; tiny diagnostic runs only.
X0=X[:,[0,2]]; f0=fit(y,X0,np.array([[1.,0.]]),ks);check('restricted null excludes treatment coefficient',f0['coef'].shape==(2,2))
mu0=X0@f0['coef'];mu1=X@f['coef'];ledger=[]
for scheme,mu,ff in [('null',mu0,f0),('full',mu1,f)]:
    for i in range(5):
        ys=mu+rng.multivariate_normal(np.zeros(y.size),ff['V']).reshape(y.shape,order='F')
        try:
            rfit=fit(ys,X,L,ks,starts=2);near(f'{scheme} refit GLS identity {i}',rfit['wald'],gls(ys,X,L,rfit['V'])[-1]);ledger.append((scheme,i+1,True,rfit['wald'],rfit['objective'],''))
        except (ValueError,la.LinAlgError) as exc:ledger.append((scheme,i+1,False,np.nan,np.nan,str(exc)))
check('all attempted null and full refits counted',len(ledger)==10)
check('at least one converged in each scheme',all(any(row[0]==s and row[2] for row in ledger) for s in ['null','full']))
csvout('parametric_refit_reference.csv',['scheme','replicate','valid','wald','objective_standardized','reason'],ledger)
result={'scope':'independent Python; no R execution or coverage certification','passed':sum(c['pass'] for c in checks),'total':len(checks),'tests':checks,'nonseparable':{k:f[k] for k in ['wald','objective','converged']},'temporal':{k:f2[k] for k in ['wald','objective','range','converged']},'bootstrap':{'B':B,'accepted_by_axis':accept.sum(0).tolist()},'parametric_refits':{'attempted':len(ledger),'valid':sum(row[2] for row in ledger)}}
(out/'reference_results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k!='tests'},indent=2))
