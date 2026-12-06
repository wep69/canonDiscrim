"""Independent numerical checks of Thomas (1992) and Thomas & Zumbo (1996).
Not an execution of the R package. Published values are rounded."""
import numpy as np, json, csv, argparse
from pathlib import Path
from scipy.linalg import eigh
from sklearn.datasets import load_iris
p=argparse.ArgumentParser();p.add_argument('--output-dir',type=Path,required=True);args=p.parse_args();out=args.output_dir;out.mkdir(parents=True,exist_ok=True)
checks=[]; benchmark=[]; records=[]
def check(n,ok): checks.append(dict(check=n,passed=bool(ok)))
def drc(M,A):
    V=np.sum(A*(M@A),axis=0); return A*(M@A)/V,abs(A)*np.sqrt(np.diag(M)[:,None]/V)
# Thomas & Zumbo 1996 Tables 1, 3 (rounded coefficients)
bE=np.array([.6326,.3635,.5512]);rE=np.array([.6268,.4484,.7992]);bT=np.array([.3973,.1651,.4414]);rT=np.array([.9978,.9875,.9979]);published=np.array([.3965,.1630,.4405])
for i in range(3):
    for label,val,ref in [('1996 table 3 E',bE[i]*rE[i],published[i]),('1996 table 3 T',bT[i]*rT[i],published[i])]:
        benchmark.append([label,i+1,val,ref,abs(val-ref)]);check(f'{label} row {i+1}',abs(val-ref)<.0002)
check('Table 3 E sum rounded',abs(sum(bE*rE)-1)<.0002);check('Table 3 T sum rounded',abs(sum(bT*rT)-1)<.0002)
# Thomas 1992 Appendix B worked example (page 361)
val=.95*np.sqrt((1+3/567*26.85)/(1+.04));benchmark.append(['1992 Appendix B PPVT',1,val,.99,abs(val-.99)]);# The printed point gives 0.995525, which rounds to 1.00, not 0.99.
# Check compatibility of rounding intervals, not exact reproduction.
lo=.945*np.sqrt((1+3/567*26.845)/(1+.045));hi=.955*np.sqrt((1+3/567*26.855)/(1+.035))
check('1992 PPVT compatible with rounded input intervals',lo<.995 and hi>.985)
# 1992 Table 1 products from printed coefficients; rounding to three digits
b=np.array([.336,-.249,.369,.800,-1.077,-.323,-.050,.419]);r=np.array([.259,-.013,.165,.479,-.306,-.298,-.171,.074]);ref=np.array([.087,.003,.061,.383,.330,.096,.009,.031]);
for i in range(8):
    v=b[i]*r[i];benchmark.append(['1992 Table 1',i+1,v,ref[i],abs(v-ref[i])]);check(f'1992 table 1 row {i+1}',abs(v-ref[i])<.001)
X,y=load_iris(return_X_y=True); means=np.array([X[y==g].mean(0) for g in np.unique(y)]);res=X-means[y];E=res.T@res;T=(X-X.mean(0)).T@(X-X.mean(0));H=T-E
for method,Em in [('classical',E),('ridge_reference',.6*E+.4*np.trace(E)/4*np.eye(4))]:
    roots,A=eigh(H,Em);A=A[:,::-1][:,:2];q,d=drc(T,A);qe,_=drc(Em,A);qh,_=drc(H,A)
    check(method+' observed sum',np.allclose(q.sum(0),1));check(method+' H and fitted E agree',np.allclose(qe,qh));check(method+' Cauchy bound',np.all(abs(q)<=d+1e-12));check(method+' total not normalized',not np.allclose(d.sum(0),1));check(method+' sign invariance',all(np.allclose(a,b) for a,b in zip(drc(T,-A),(q,d))))
    if method=='classical':
        check('classical observed and fitted agree',np.allclose(q,qe)); scale=np.diag([.1,2,3,10]);check('units invariance',all(np.allclose(a,b) for a,b in zip(drc(scale@T@scale,np.linalg.solve(scale,A)),(q,d))))
        # total-standardized coefficients equal total DRC magnitudes
        B=A/np.sqrt(np.sum(A*(T@A),axis=0));b=B*np.sqrt(np.diag(T))[:,None];r=(T@B)/np.sqrt(np.diag(T))[:,None];check('consistent bTT times rT',np.allclose(b*r,q));check('total DRC abs bTT',np.allclose(abs(b),d))
    else: check('stabilized observed differs from fitted',not np.allclose(q,qe))
    for k in range(2):
        for j in range(4):records.append([method,k+1,j+1,q[j,k],d[j,k],qe[j,k]])
# Suppressor: mean contrast only on variable 2, correlation .7.
E=np.array([[1,.7],[.7,1]]);H=np.diag([0.,1.]);a=np.linalg.solve(E,[0,1])[:,None];q,d=drc(H+E,a);check('zero parallel with nonzero total',abs(q[0,0])<1e-12 and d[0,0]>.3)
with (out/'published_benchmarks.csv').open('w',newline='') as f:w=csv.writer(f);w.writerow(['source','row','computed','published_rounded','absolute_error']);w.writerows(benchmark)
with (out/'iris_DRC_reference.csv').open('w',newline='') as f:w=csv.writer(f);w.writerow(['reference_method','axis','variable_index','parallel_observed','total_observed','parallel_fitted']);w.writerows(records)
result={'scope':'independent Python algebra; not R execution','passed':sum(x['passed'] for x in checks),'total':len(checks),'checks':checks};(out/'reference_results.json').write_text(json.dumps(result,indent=2)+'\n');print(result['passed'],result['total']);assert result['passed']==result['total'],[x for x in checks if not x['passed']]
