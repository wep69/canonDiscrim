"""Independent NumPy/SciPy prediction and nested-CV oracle, not execution of R."""
import numpy as np, pandas as pd, json, time
from pathlib import Path
from scipy.special import logsumexp
from scipy.stats import median_abs_deviation
from sklearn.datasets import load_iris
from sklearn.model_selection import StratifiedKFold, StratifiedGroupKFold
from sklearn.metrics import accuracy_score, balanced_accuracy_score, f1_score, log_loss
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
OUT=Path(__file__).resolve().parent
checks=[]
def ck(name,ok):
    checks.append(dict(check=name,passed=bool(ok))); assert ok,name

def fit(X,y,method='ridge',lam=.1,screen=None,threshold=.25,bandwidth=1.,prior='sample'):
    lev,yi=np.unique(y,return_inverse=True); n,p=X.shape; G=len(lev); counts=np.bincount(yi)
    robust=method=='resistant_centroid'; c=np.median(X,axis=0) if robust else X.mean(0); sd=median_abs_deviation(X,axis=0,scale='normal') if robust else X.std(0,ddof=1); idx=np.flatnonzero(sd>0); Z=(X[:,idx]-c[idx])/sd[idx]; M=np.stack([(np.median if robust else np.mean)(Z[yi==k],axis=0) for k in range(G)])
    if screen is not None:
        if screen>len(idx): raise ValueError('screen exceeds features')
        jj=np.argsort(-np.sum(counts[:,None]*M**2,0)/np.sum(Z**2,0),kind='stable')[:screen]; idx=idx[jj]; Z=Z[:,jj]; M=M[:,jj]
    p=Z.shape[1]; W=Z-M[yi]; prior=np.repeat(1/G,G) if prior=='equal' else counts/n; r=lam*np.sum(W**2)/((n-G)*p)
    def predict(T):
        A=(T[:,idx]-c[idx])/sd[idx]; L=[]
        if method=='ridge':
            _,s,Vt=np.linalg.svd(W,full_matrices=False); V=Vt.T; B=M.T; P=V.T@B; U=V@(P/((1-lam)*s[:,None]**2/(n-G)+r))+(B-V@P)/r
            scores=A@U-.5*np.sum(B*U,0)
        else:
            for k in range(G):
                if method=='qda':
                    D=A-M[k]; S=(1-lam)*W[yi==k].T@W[yi==k]/(counts[k]-1)+r*np.eye(p); C=np.linalg.cholesky(S); z=-.5*np.sum(np.linalg.solve(C,D.T)**2,0)-np.log(np.diag(C)).sum()
                elif method in ('sparse_centroid','resistant_centroid'):
                    s=median_abs_deviation(W,axis=0,scale='normal') if robust else np.sqrt(np.sum(W**2,0)/(n-G)); s=np.sqrt((1-lam)*s*s+lam*np.mean(s*s)); m=M[k] if robust else np.sign(M[k])*np.maximum(abs(M[k])-threshold*s,0); z=-.5*np.sum(((A-m)/s)**2,1)
                else:
                    D=A[:,None,:]-Z[yi==k][None,:,:]; z=logsumexp(-np.sum(D**2,2)/(2*bandwidth**2),axis=1)-np.log(counts[k])
                L.append(z)
            scores=np.column_stack(L)
        scores+=np.log(prior); return np.exp(scores-logsumexp(scores,axis=1,keepdims=True))
    return predict,idx

def metrics(y,P):
    yp=P.argmax(1); return dict(accuracy=accuracy_score(y,yp),balanced_accuracy=balanced_accuracy_score(y,yp),macro_f1=f1_score(y,yp,average='macro',zero_division=0),log_loss=log_loss(y,P,labels=np.arange(P.shape[1])),brier=np.mean(np.sum((P-np.eye(P.shape[1])[y])**2,1)))

def splits(y,k,seed,units=None):
    X=np.zeros((len(y),1)); return list(StratifiedKFold(k,shuffle=True,random_state=seed).split(X,y)) if units is None else list(StratifiedGroupKFold(k,shuffle=True,random_state=seed).split(X,y,units))

def nested(X,y,grid,seed=5,units=None,outer=5,inner=3,scenario='iris'):
    methods=list(dict.fromkeys(c['method'] for c in grid)); tracks=['selected_pipeline']+methods; predictions={m:np.full((len(y),len(np.unique(y))),np.nan) for m in tracks}; choices=[]; audit=[]
    for k,(tr,te) in enumerate(splits(y,outer,seed,units)):
        if units is not None: ck(f'{scenario} outer {k} unit disjoint',not set(units[tr])&set(units[te]))
        inner_plan=splits(y[tr],inner,seed+k+1,None if units is None else units[tr]); score=[]
        for h,(a,b) in enumerate(inner_plan):
            ck(f'{scenario} inner {k}/{h} outer assessment excluded',not set(tr[a])&set(te) and not set(tr[b])&set(te))
            if units is not None: ck(f'{scenario} inner {k}/{h} units disjoint',not set(units[tr[a]])&set(units[tr[b]]))
        for cfg in grid:
            P=np.full((len(tr),len(np.unique(y))),np.nan)
            try:
                for a,b in inner_plan:
                    f,_=fit(X[tr[a]],y[tr[a]],**cfg); P[b]=f(X[tr[b]])
                score.append(metrics(y[tr],P)['balanced_accuracy'])
            except (ValueError,np.linalg.LinAlgError): score.append(np.nan)
        for m in tracks:
            ids=[i for i,cfg in enumerate(grid) if np.isfinite(score[i]) and (m=='selected_pipeline' or cfg['method']==m)]
            if not ids: continue
            j=max(ids,key=lambda i:score[i]); f,idx=fit(X[tr],y[tr],**grid[j]); predictions[m][te]=f(X[te]); choices.append(dict(scenario=scenario,outer=k+1,track=m,candidate=j+1,inner_balanced_accuracy=score[j],n_selected=len(idx)))
            audit.extend(dict(scenario=scenario,outer=k+1,track=m,row=int(i)+1,truth=int(y[i]),estimate=int(predictions[m][i].argmax()),**{f'p{l}':float(pr) for l,pr in enumerate(predictions[m][i])}) for i in te)
    res=[]
    for m,P in predictions.items():
        ck(f'{scenario} {m} complete outer coverage',np.isfinite(P).all()); ck(f'{scenario} {m} normalized posterior',np.allclose(P.sum(1),1))
        res.append(dict(scenario=scenario,track=m,n=len(y),**metrics(y,P)))
    return res,choices,audit

def main():
    t=time.perf_counter(); X,y=load_iris(return_X_y=True); rng=np.random.default_rng(812); grid=[dict(method='ridge',lam=.1),dict(method='ridge',lam=.5),dict(method='qda',lam=.2),dict(method='sparse_centroid',threshold=.25),dict(method='resistant_centroid'),dict(method='kernel',bandwidth=.5),dict(method='kernel',bandwidth=1.)]
    # Exact dense ridge comparison; high dimensional and one-feature cases.
    for n,p in [(60,4),(30,80),(30,1)]:
        Z=rng.normal(size=(n,p)); g=np.repeat(np.arange(3),n//3); Z[g==1,0]+=1; Z[g==2,0]-=1
        for lam in [.01,.3,1.]:
            f,_=fit(Z,g,lam=lam); A=(Z-Z.mean(0))/Z.std(0,ddof=1); M=np.stack([A[g==k].mean(0) for k in range(3)]); W=A-M[g]; S=W.T@W/(n-3); C=(1-lam)*S+lam*np.trace(S)/p*np.eye(p); U=np.linalg.solve(C,M.T); L=A@U-.5*np.sum(M.T*U,0); P=np.exp(L-logsumexp(L,1,keepdims=True)); ck(f'dense vs SVD n{n} p{p} lambda{lam}',np.allclose(f(Z),P,atol=1e-9))
    for cfg in grid:
        f,_=fit(X,y,**cfg); P=f(X[:8]); ck(f'{cfg} normalized finite scores',np.isfinite(P).all() and np.allclose(P.sum(1),1)); ck(f'{cfg} batch invariance',np.allclose(P,np.vstack([f(X[i:i+1]) for i in range(8)])))
    f,_=fit(X,y,method='sparse_centroid',threshold=1e3,prior='equal'); ck('all centroid components thresholded: prior only',np.allclose(f(X[:5]),1/3))
    # Comparison of classical LDA against a directly computed Gaussian rule (no shrinkage).
    Z=(X-X.mean(0))/X.std(0,ddof=1); M=np.stack([Z[y==k].mean(0) for k in range(3)]); W=Z-M[y]; U=np.linalg.solve(W.T@W/(len(y)-3),M.T); L=Z@U-.5*np.sum(M.T*U,0); lda=LinearDiscriminantAnalysis().fit(Z,y); ck('classical direct Gaussian decision vs sklearn LDA',np.array_equal(L.argmax(1),lda.predict(Z)))
    res=[]; choices=[]; audit=[]
    scenarios=[('iris',X,y,None),('iris_grouped_pairs',X,y,np.repeat(np.arange(75),2))]
    # Nonlinear XOR; two modes in each class, no claim of canonical axes.
    n=240; a=rng.choice([-1,1],size=(n,2)); g=(a[:,0]*a[:,1]>0).astype(int); Z=a+rng.normal(0,.35,(n,2)); scenarios.append(('synthetic_xor',Z,g,None))
    for name,Z,g,u in scenarios:
        r,c,a=nested(Z,g,grid,units=u,scenario=name);res+=r;choices+=c;audit+=a
    # Null supervised screening leakage demonstration; independent synthetic repetitions.
    leak=[]
    for rep in range(30):
        g=np.repeat([0,1],40); Z=rng.normal(size=(80,500)); tr0,te0=next(iter(splits(g,4,100+rep)))
        full,_=fit(Z,g,screen=5); # select features globally, then refit using training only on leaked subset
        _,idx=fit(Z,g,screen=5); wrong,_=fit(Z[tr0][:,idx],g[tr0]); right,_=fit(Z[tr0],g[tr0],screen=5)
        leak.append(dict(rep=rep+1,global_screen=accuracy_score(g[te0],wrong(Z[te0][:,idx]).argmax(1)),training_screen=accuracy_score(g[te0],right(Z[te0]).argmax(1))))
    pd.DataFrame(res).to_csv(OUT/'predictive_reference.csv',index=False);pd.DataFrame(choices).to_csv(OUT/'nested_choices_reference.csv',index=False);pd.DataFrame(audit).to_csv(OUT/'outer_predictions_reference.csv',index=False);pd.DataFrame(leak).to_csv(OUT/'leakage_reference.csv',index=False)
    summary=dict(scope='Independent Python oracle; R not executed',passed=sum(x['passed'] for x in checks),total=len(checks),checks=checks,elapsed_seconds=time.perf_counter()-t,leakage_means=pd.DataFrame(leak).mean(numeric_only=True).to_dict(),scenarios=len(scenarios),null_repetitions=len(leak));(OUT/'reference_results.json').write_text(json.dumps(summary,indent=2)+'\n');print(summary['passed'],summary['total']);print(pd.DataFrame(res).to_string(index=False));print(summary['leakage_means'])
if __name__=='__main__': main()
