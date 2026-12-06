"""Independent reference tests for advanced CDA attribution, not R execution."""
import itertools, json, csv
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from scipy.stats import spearmanr, kendalltau
from sklearn.datasets import load_iris
from math import factorial
OUT=Path(__file__).resolve().parents[1]/'inst/metadata/phase04/final'
OUT.mkdir(parents=True,exist_ok=True)
checks=[]
def check(name, a, b=True, tol=1e-9):
    ok=bool(np.allclose(a,b,rtol=tol,atol=tol)); checks.append(dict(check=name,passed=ok)); assert ok,name

def matrices(X,y):
    H=np.zeros((X.shape[1],)*2); E=H.copy(); mean=X.mean(0)
    for k in np.unique(y):
        A=X[y==k]; m=A.mean(0); H+=len(A)*np.outer(m-mean,m-mean); E+=(A-m).T@(A-m)
    return H,E

def game(H,E,crit):
    p=len(H); v=[]
    for mask in range(2**p):
        S=[j for j in range(p) if mask>>j&1]
        if not S: v.append(0.);continue
        l=np.maximum(eigh(H[np.ix_(S,S)],E[np.ix_(S,S)],eigvals_only=True),0)
        v.append(dict(pillai=np.sum(l/(1+l)),log_wilks=np.log1p(l).sum(),hotelling_lawley=l.sum(),roy=l.max())[crit])
    return np.array(v)
def common(v):
    p=(len(v)-1).bit_length(); full=len(v)-1
    # Explicit inclusion-exclusion, independent of the R fast transform.
    c=np.zeros(len(v))
    for S in range(1,len(v)):
        T=S
        while True:
            c[S]+=(-1)**(S.bit_count()-T.bit_count())*(v[full]-v[full^T])
            if not T: break
            T=(T-1)&S
    sh=np.array([sum(c[S]/S.bit_count() for S in range(1,len(v)) if S>>j&1) for j in range(p)])
    return c,sh

def permutation_shapley(v):
    p=(len(v)-1).bit_length(); res=np.zeros(p)
    for order in itertools.permutations(range(p)):
        S=0
        for j in order:
            N=S|(1<<j);res[j]+=v[N]-v[S];S=N
    return res/factorial(p)

X,y=load_iris(return_X_y=True); H,E=matrices(X,y); T=H+E
rng=np.random.default_rng(421); rows=[]
for label,Q in [('observed',E),('ridge',E+np.eye(4)*20)]:
    for crit in ('pillai','log_wilks','hotelling_lawley','roy'):
        v=game(H,Q,crit); c,sh=common(v); check(label+crit+' conservation',c.sum(),v[-1]);check(label+crit+' Shapley',sh,permutation_shapley(v))
        for S in range(1,len(v)):
            check(label+crit+' reconstruct '+str(S),sum(c[U] for U in range(1,len(v)) if U&S),v[S])
            rows.append(dict(metric=label,criterion=crit,subset_id=S,estimate=c[S],order=S.bit_count()))
        check(label+crit+' unique deletion',c[1<<np.arange(4)],v[-1]-v[(len(v)-1)^(1<<np.arange(4))])
# A simple two-variable game where a suppressor yields negative shared commonality.
Hs=np.outer([0.,1.],[0.,1.]); Es=np.array([[1.,.8],[.8,1.]])
c,sh=common(game(Hs,Es,'hotelling_lawley'));check('suppression example has negative shared component',c[3]<0)
# Rank projector in standardized coefficient coordinates; compare independent QR and SVD.
roots,A=eigh(H,E); A=A[:,-2:]
def participation(A,E):
    B=np.sqrt(np.diag(E))[:,None]*A; Q,_=np.linalg.qr(B);return np.sum(Q**2,axis=1)/A.shape[1]
z=participation(A,E);check('projector sum',z.sum(),1);check('basis invariance',participation(A@np.array([[2.,.3],[1.,3.]]),E),z)
D=np.diag([.1,3,10,.2]);check('unit equivariance',participation(np.linalg.solve(D,A),D@E@D),z)
U,_,_=np.linalg.svd(np.sqrt(np.diag(E))[:,None]*A,full_matrices=False);check('QR SVD parity',np.sum(U**2,axis=1)/2,z)
for k,a in enumerate(A.T):
    den=a@T@a; p=a*(T@a)/den; total=abs(a)*np.sqrt(np.diag(T)/den)
    for S in ([0],[1,2],list(range(4))):
        b=np.zeros(4);b[S]=a[S];check(f'axis {k} subset {S} parallel',b@T@a/den,p[S].sum())
        if len(S)==1:check(f'axis {k} singleton magnitude',np.sqrt(b@T@b/den),total[S[0]])
        if len(S)==4:check(f'axis {k} full magnitude',np.sqrt(b@T@b/den),1)
check('rank agreement identical',spearmanr([1,2,3,4],[1,2,3,4]).statistic,1)
check('rank agreement reversed',kendalltau([1,2,3,4],[4,3,2,1]).statistic,-1)
with (OUT/'iris_commonality_reference.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
with (OUT/'iris_subspace_reference.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['variable','fraction']);w.writerows(zip(['Sepal.Length','Sepal.Width','Petal.Length','Petal.Width'],z))
(OUT/'reference_04DEF_results.json').write_text(json.dumps(dict(scope='independent Python reference only',passed=sum(x['passed'] for x in checks),total=len(checks),checks=checks),indent=2)+'\n')
print(f'{len(checks)}/{len(checks)} independent reference checks passed')
