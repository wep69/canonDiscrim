"""Independent NumPy oracle for 02A; does not import/execute R."""
import json, numpy as np
from pathlib import Path
from scipy.linalg import eigh
from sklearn.datasets import load_iris
checks=[]
def check(name, condition, value=None):
    checks.append(dict(check=name,passed=bool(condition),value=value))
def close(name,a,b,tol=1e-10):
    a,b=np.asarray(a),np.asarray(b); err=float(np.max(np.abs(a-b))/max(1,float(np.max(np.abs(b)))))
    check(name,err<=tol,err)
def matrices(X,g,w):
    X=np.asarray(X,float);w=np.asarray(w,float);g=np.asarray(g)
    levels=np.unique(g); masses=np.array([w[g==k].sum() for k in levels]);
    if np.any(masses<=0): raise ValueError('zero group mass')
    # Matrix projection construction, distinct from the R group loop.
    Z=(g[:,None]==levels).astype(float); means=(Z.T@(w[:,None]*X))/masses[:,None]
    u=np.average(X,axis=0,weights=w); U=X-Z@means; V=Z@means-u; C=X-u
    return tuple((A*np.sqrt(w[:,None])).T@(A*np.sqrt(w[:,None])) for A in (U,V,C))
X=np.array([[0,0],[2,0],[4,2],[4,4]]);g=np.array([0,0,1,1]);w=np.array([1,3,2,2]);E,H,T=matrices(X,g,w)
close('exact E',E,np.diag([3,4]));close('exact H',H,2*np.outer([2.5,3],[2.5,3]));close('exact T',T,np.diag([3,4])+2*np.outer([2.5,3],[2.5,3]))
X,g=load_iris(return_X_y=True); w=np.arange(len(g))%3+1; E,H,T=matrices(X,g,w)
close('weighted closure',T,H+E); check('H rank bound',np.linalg.matrix_rank(H,tol=1e-9)<=len(np.unique(g))-1)
check('observed PSD',all(np.min(np.linalg.eigvalsh(M))>=-1e-9 for M in [H,E,T]))
i=np.repeat(np.arange(len(g)),w); M2=matrices(X[i],g[i],np.ones(len(i)))
for nm,a,b in zip(['E','H','T'],[E,H,T],M2):close('frequency expansion '+nm,a,b)
order=np.arange(len(g))[::-1]; M3=matrices(X[order],g[order],w[order]);close('row permutation',M3,[E,H,T]);close('translation',matrices(X+np.array([10,-4,8,2]),g,w),[E,H,T]); D=np.diag([.1,2,3,4]);close('unit change congruence',matrices(X@D,g,w),[D@M@D for M in [E,H,T]])
Er=.8*E+.2*np.mean(np.diag(E))*np.eye(len(E));check('ridge changes error metric',not np.allclose(E,Er));check('ridge metric PD',np.min(np.linalg.eigvalsh(Er))>0)
Xd=np.column_stack([X,X[:,2]]);Ed,Hd,Td=matrices(Xd,g,w);check('duplicate yields singular observed E',np.linalg.matrix_rank(Ed)==4)
check('univariate condition',np.linalg.cond(np.array([[2.]]))==1);check('singular condition',np.isinf(np.linalg.cond(np.diag([2,1,0]))));close('condition scale invariance',np.linalg.cond(np.diag([2,1])*1e-100),2)
try:matrices(X,g,(g!=0).astype(float)); rejected=False
except ValueError:rejected=True
check('zero group mass rejected',rejected)
E0,H0,T0=matrices(X,g,np.ones(len(g)));roots=eigh(H0,E0,eigvals_only=True)[::-1];close('iris roots reference',roots[:2],[32.191929198278,.285391042623],1e-8)
result={'scope':'Independent mathematical oracle, not R runtime validation','passed':sum(x['passed'] for x in checks),'total':len(checks),'checks':checks}
print(json.dumps(result,indent=2)); assert result['passed']==result['total']
