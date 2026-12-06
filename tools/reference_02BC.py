"""Independent mathematical checks, not execution of R source. Python 3, numpy, scipy, sklearn."""
from pathlib import Path
import argparse,json
import numpy as np
from scipy.linalg import eigh, subspace_angles
from sklearn.datasets import load_iris
p=argparse.ArgumentParser();p.add_argument('--output',type=Path);args=p.parse_args()
checks=[]
def check(name, ok):
    checks.append({'check':name,'pass':bool(ok)})
def close(a,b,rtol=1e-9,atol=1e-11): return np.allclose(a,b,rtol=rtol,atol=atol)
def moments(x,g,w):
    mu=np.average(x,axis=0,weights=w); lev=np.unique(g)
    means=np.array([np.average(x[g==k],axis=0,weights=w[g==k]) for k in lev]); mass=np.array([w[g==k].sum() for k in lev]);
    residual=x-means[np.searchsorted(lev,g)]; h=(means-mu)*np.sqrt(mass[:,None]); e=residual*np.sqrt(w[:,None]); t=(x-mu)*np.sqrt(w[:,None]);
    return h.T@h,e.T@e,t.T@t,mu,means,mass,residual

def cor(x,y,w):
    x=x-np.average(x,axis=0,weights=w);y=y-np.average(y,axis=0,weights=w)
    x=x*np.sqrt(w[:,None]);y=y*np.sqrt(w[:,None]);d=np.outer(np.linalg.norm(x,axis=0),np.linalg.norm(y,axis=0));return (x.T@y)/d

def fit(x,g,w,f):
    h,e,t,mu,m,mass,res=moments(x,g,w*f);df=f.sum()-len(mass)
    roots,a=eigh(h,e);roots=roots[::-1];a=a[:,::-1]*np.sqrt(df);k=np.sum(roots>1e-10*max(roots));roots=roots[:k];a=a[:,:k]
    z=(x-mu)@a;zmu=(m-mu)@a
    return dict(h=h,e=e,t=t,roots=roots,a=a,prior=mass/mass.sum(),total=cor(x,z,w*f),pooled=cor(res,res@a,w*f),between=cor(m,zmu,mass),sd_total=np.sqrt(np.diag(t)/(f.sum()-1)),df=df,cent=zmu)

x,g=load_iris(return_X_y=True);a=fit(x,g,np.ones(len(g)),np.ones(len(g)))
check('02B iris reference roots',close(a['roots'],[32.191929198278,0.285391042623],rtol=1e-7))
check('02B normalized fitted metric',close(a['a'].T@a['e']@a['a']/a['df'],np.eye(2)))
check('02B generalized residual',close(a['h']@a['a'],(a['e']@a['a'])*a['roots']))
share=a['roots']/a['roots'].sum();check('02B full vs retained share',share[0]<1 and close(share.sum(),1))
check('02B full Wilks for retained first axis',close(np.exp(-np.log1p(a['roots']).sum()),np.prod(1/(1+a['roots']))))
check('02B roots positive below absolute 1e-10',close(eigh(np.diag([1e-14,2e-15]),np.eye(2),eigvals_only=True)[::-1]/[1e-14,2e-15],[1,1]))
check('02B common scale invariance',close(eigh(a['h']*1e-100,a['e']*1e-100,eigvals_only=True)[::-1][:2],a['roots']))
check('02B scalar root',close(eigh([[3]],[[2]],eigvals_only=True),[1.5]))
check('02B exact tie gap',close(np.diff(eigh(np.diag([2.,2.,0.]),np.eye(3),eigvals_only=True)[::-1])[0],0))
check('02B zero separation',np.all(eigh(np.zeros((2,2)),np.eye(2),eigvals_only=True)==0))
check('02B indefinite error matrix example',np.min(np.linalg.eigvalsh(np.diag([1.,-1.])))<0)
check('02B no manufactured third axis',len(a['roots'])==2)
f=np.resize([1,2,4,0],len(g));keep=f>0;ii=np.repeat(np.arange(len(g)),f)
b=fit(x[keep],g[keep],np.ones(keep.sum()),f[keep]);c=fit(x[ii],g[ii],np.ones(len(ii)),np.ones(len(ii)))
for name in ('h','e','t','roots','prior','sd_total','df'):check('02C frequency parity '+name,close(b[name],c[name]))
sign=np.sign(np.sum(b['a']*c['a'],axis=0))
for name in ('a','total','pooled','between','cent'):check('02C frequency parity '+name,close(b[name]*sign,c[name]))
w=np.resize([.5,1,2,3,4],len(g));b=fit(x[keep],g[keep],w[keep],f[keep]);c=fit(x[ii],g[ii],w[ii],np.ones(len(ii)))
for name in ('h','e','t','roots','prior','sd_total','df'):check('02C combined analytic and frequency parity '+name,close(b[name],c[name]))
sign=np.sign(np.sum(b['a']*c['a'],axis=0))
for name in ('total','pooled','between'):check('02C combined weighted structure '+name,close(b[name]*sign,c[name]))
check('02C expanded Kish size',close((w[ii].sum()**2)/(w[ii]@w[ii]),(np.sum(w*f)**2)/np.sum(w*w*f)))
check('02C unit analytic weights Kish equals frequency count',close(f.sum()**2/f.sum(),f.sum()))
mask=g!=2;two=fit(x[mask],g[mask],np.ones(mask.sum()),np.ones(mask.sum()));check('02C two-group between structure',close(abs(two['between']),np.ones((4,1))))
check('02C full SSCP closure',close(b['t'],b['h']+b['e']))
result={'scope':'Independent scipy generalized eigenproblem and NumPy moment reference; no R execution','passed':sum(c['pass'] for c in checks),'total':len(checks),'checks':checks}
print(json.dumps(result,indent=2));
if args.output:args.output.write_text(json.dumps(result,indent=2)+'\n')
if result['passed']!=result['total']:raise SystemExit(1)
