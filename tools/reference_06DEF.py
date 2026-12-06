"""Independent numerical/graphic oracle, not R execution. Python 3, numpy/scipy/sklearn/matplotlib."""
import sys, json, csv
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from sklearn.datasets import load_iris
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out=Path(sys.argv[1] if len(sys.argv)>1 else 'reference_06DEF'); out.mkdir(parents=True,exist_ok=True)
figs=out/'figures';figs.mkdir(exist_ok=True)
checks=[]
def test(name,condition):
    checks.append({'check':name,'pass':bool(condition)})
    assert condition,name
def close(a,b,tol=1e-8): return np.allclose(a,b,atol=tol,rtol=tol)
def scat(X,g):
    means=np.stack([X[g==j].mean(0) for j in np.unique(g)]); center=X.mean(0); D=X-means[g]; E=D.T@D; T=(X-center).T@(X-center); H=T-E
    return H,E,T,means,center,len(g)-len(means)
def fit(X,g,lam=0):
    H,E,T,C,m,df=scat(X,g); Er=(1-lam)*E+lam*np.trace(E)/E.shape[0]*np.eye(E.shape[0]); roots,A=eigh(H,Er); ix=np.argsort(roots)[::-1]; roots=roots[ix]; A=A[:,ix]*np.sqrt(df); keep=roots>1e-10*roots.max(); return H,E,T,Er,roots[keep],A[:,keep],C,m,df
def root(M):
    e,Q=eigh((M+M.T)/2); e[e<max(abs(e))*1e-10]=0;return (Q*np.sqrt(e))@Q.T
def whiten(M):
    e,Q=eigh(M);return (Q/np.sqrt(e))@Q.T
def corr(M,A):return M@A/np.sqrt(np.outer(np.diag(M),np.diag(A.T@M@A)))
def ellipse(M):
    t=np.linspace(0,2*np.pi,361);return np.stack([np.cos(t),np.sin(t)],1)@root(M).T
def wire(M):
    theta=np.linspace(0,2*np.pi,121); B=root(M); rings=[]
    for a in np.linspace(0,np.pi,9):rings.append(np.stack([np.sin(a)*np.cos(theta),np.sin(a)*np.sin(theta),np.full_like(theta,np.cos(a))],1)@B.T)
    for a in np.linspace(0,np.pi,7)[:-1]:rings.append(np.stack([np.cos(a)*np.sin(theta),np.sin(a)*np.sin(theta),np.cos(theta)],1)@B.T)
    return rings
def save(fig,name):
    fig.savefig(figs/(name+'.svg'),bbox_inches=None);fig.savefig(figs/(name+'.png'),dpi=300,bbox_inches=None);plt.close(fig)
X,g=load_iris(return_X_y=True); H,E,T,Er,roots,A,C,m,df=fit(X,g)
test('Iris has exactly two positive roots',len(roots)==2)
test('SSCP closure',close(H+E,T))
test('canonical fitted error identity',close(A.T@E@A/df,np.eye(2)))
test('canonical H diagonal roots',close(A.T@H@A/df,np.diag(roots)))
for name,M in [('H',A.T@H@A/df),('E',A.T@E@A/df)]:
    path=ellipse(M);test(name+' ellipse metric boundary',close(np.einsum('ij,jk,ik->i',path,np.linalg.inv(M),path),1));test(name+' ellipse closed',close(path[0],path[-1]))
H,E,T,Er,roots,A,C,m,df=fit(X,g,.2)
P=A.T@E@A/df;Q=A.T@Er@A/df; V=A.T@H@A/df
test('ridge fitted E identity',close(Q,np.eye(2)));test('ridge observed E differs',not close(P,Q));test('ridge H diagonal',close(V,np.diag(roots)))
W=whiten(P);test('whitened observed E identity',close(W.T@P@W,np.eye(2)));test('common transform preserves generalized roots',close(eigh(W.T@V@W,W.T@P@W,eigvals_only=True),eigh(V,P,eigvals_only=True)))
# Original response plane; independent direct projection.
B=np.eye(4)[:,[0,2]];test('response H projection',close(B.T@H@B,H[np.ix_([0,2],[0,2])]))
test('response E projection',close(B.T@E@B,E[np.ix_([0,2],[0,2])]))
# Rank-one contrast with full residual E.
v=np.array([1.,-2.,.5]);M=np.outer(v,v);Z=np.concatenate(wire(M));test('rank-one contrast shape',np.linalg.matrix_rank(M)==1);test('no artificial thickness',close(Z@ (np.eye(3)-np.outer(v,v)/(v@v)),0))
# Iris observed H in three response coordinates is rank two.
M=H[:3,:3]/df;Z=np.concatenate(wire(M));test('Iris response H rank two',np.linalg.matrix_rank(M,tol=1e-8)==2);test('rank-two wire within degenerate shape',np.max(np.einsum('ij,jk,ik->i',Z,np.linalg.pinv(M),Z))<=1+1e-8)
# Fixed synthetic design, genuine 3D roots.
rng=np.random.default_rng(2026); G=np.repeat(np.arange(4),30); X3=rng.normal(size=(120,4)); X3[:,:3]+=4*np.eye(4)[G,:3]
H3,E3,T3,Er3,r3,A3,C3,m3,df3=fit(X3,G)
test('synthetic four groups three canonical roots',len(r3)==3);test('synthetic E identity',close(A3.T@E3@A3/df3,np.eye(3)));test('synthetic H diagonal',close(A3.T@H3@A3/df3,np.diag(r3)))
for n,M in [('synthetic H',A3.T@H3@A3/df3),('synthetic E',A3.T@E3@A3/df3)]:
    rings=wire(M); Z=np.concatenate(rings);test(n+' wire boundary',close(np.einsum('ij,jk,ik->i',Z,np.linalg.inv(M),Z),1));test(n+' ring closure',all(close(z[0],z[-1]) for z in rings))
S=(X3-m3)@A3;Cs=(C3-m3)@A3;R=corr(T3,A3);mult=.65*np.linalg.norm(S,axis=1).max();Vs=R*mult
test('score centroids equal group mean',close(Cs,np.stack([S[G==i].mean(0) for i in range(4)])));test('correlation bound',np.max(abs(R))<=1+1e-12);test('correlation equals direct observed score correlation',close(R,np.corrcoef(X3.T,S.T)[:4,4:]));test('single display multiplier',close(Vs/mult,R))
# Fixed-axis centroid bootstrap regions: reference-centered displacement quantile.
D=np.stack([np.stack([S[rng.choice(np.flatnonzero(G==i),30,replace=True)].mean(0) for i in range(4)]) for _ in range(499)])
regions=[]
for i in range(4):
    d=D[:,i,:]-Cs[i]; M=np.cov(d,rowvar=False); q=np.quantile(np.sqrt(np.einsum('ij,jk,ik->i',d,np.linalg.inv(M),d)),.95,method='inverted_cdf'); shape=M*q*q; Z=np.concatenate(wire(shape));test(f'group {i+1} centroid boundary',close(np.einsum('ij,jk,ik->i',Z,np.linalg.inv(shape),Z),1));test(f'group {i+1} empirical inclusion',np.mean(np.einsum('ij,jk,ik->i',d,np.linalg.inv(shape),d)<=1+1e-12)>=.95);regions.append(shape)
# Actual reference tables.
with (out/'synthetic_score_reference.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['row','group','Can1','Can2','Can3']);w.writerows([[i+1,G[i]+1,*z] for i,z in enumerate(S)])
with (out/'synthetic_vector_reference.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['variable','r1','r2','r3','display1','display2','display3','multiplier']);w.writerows([[f'Y{i+1}',*r,*v,mult] for i,(r,v) in enumerate(zip(R,Vs))])
with (out/'synthetic_data.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['group','Y1','Y2','Y3','Y4']);w.writerows([[G[i]+1,*z] for i,z in enumerate(X3)])
# Reference graphics use the declared common df scaling, not R-produced plots.
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
fig,ax=plt.subplots(1,2,figsize=(10,4.6),layout='constrained')
for a,mode,M1,M2 in [(ax[0],'Observed',V,P),(ax[1],'Fitted',V,Q)]:
    for n,M,col,ls in [('H',M1,'#C44E52','-'),('E',M2,'#17678B','--')]:z=ellipse(M);a.plot(*z.T,label=n,color=col,ls=ls,lw=2)
    a.axhline(0,color='.85',lw=.5);a.axvline(0,color='.85',lw=.5);a.set_aspect('equal');a.set_title(mode);a.set_xlabel('Can1');a.set_ylabel('Can2');a.legend()
fig.suptitle('Iris | Ridge HE geometry (lambda = 0.2)\nH and E / residual df; descriptive only');save(fig,'01_ridge_he_2d')
fig=plt.figure(figsize=(8.6,6.6));fig.subplots_adjust(left=.08,right=.81,bottom=.10,top=.86);ax=fig.add_subplot(111,projection='3d'); allz=[]
for name,M,col in [('H',A3.T@H3@A3/df3,'#C44E52'),('E',A3.T@E3@A3/df3,'#17678B')]:
    for j,z in enumerate(wire(M)):ax.plot(*z.T,c=col,lw=.85,alpha=.8,label=name if j==0 else None);allz.append(z)
Z=np.concatenate(allz);ax.set_box_aspect(np.ptp(Z,axis=0));ax.set(xlabel='Can1',ylabel='Can2',zlabel='Can3',title='Simulated four groups | Native HE 3D\nCommon residual df scale; descriptive only');ax.zaxis.labelpad=8;ax.legend();save(fig,'02_he_3d')
fig=plt.figure(figsize=(10,7.4));fig.subplots_adjust(left=.08,right=.81,bottom=.12,top=.86);ax=fig.add_subplot(111,projection='3d');palette=['#0072B2','#D55E00','#009E73','#CC79A7'];bounds=[S,Vs]
for i,col in enumerate(palette):
    z=S[G==i];ax.scatter(*z.T,s=10,alpha=.45,color=col,label=f'Group {i+1}');ax.scatter(*Cs[i],s=60,marker='D',color=col)
    for z in wire(regions[i]):ax.plot(*(z+Cs[i]).T,color=col,alpha=.8,lw=.65);bounds.append(z+Cs[i])
for i,v in enumerate(Vs):ax.plot(*np.stack([np.zeros(3),v]).T,c='.2',lw=1.6);ax.text(*v,f'Y{i+1}',color='.15')
ax.set_box_aspect(np.ptp(np.concatenate(bounds),axis=0));ax.set(xlabel='Can1',ylabel='Can2',zlabel='Can3',title='Simulated scores, centroids and structure vectors\nFixed-axis 95% empirical bootstrap regions (499 draws)');ax.zaxis.labelpad=8;ax.legend(loc='upper left');fig.text(.08,.02,f'Correlation vector multiplier: {mult:.2f}. Region coverage not certified.',fontsize=9);save(fig,'03_triplot_3d')
result={'scope':'Independent Python geometry reference; no R execution','passed':sum(c['pass'] for c in checks),'total':len(checks),'checks':checks,'bootstrap_draws':499}
(out/'reference_results.json').write_text(json.dumps(result,indent=2)+'\n');print(f"{result['passed']}/{result['total']} checks passed")
