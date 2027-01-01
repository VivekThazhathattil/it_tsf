"""Audit checks for ch33 (qa 151-200): FWL example (ML7#2), lasso support (ML7#8), separable logistic slopes (ML8#3)."""
import numpy as np
from sklearn.linear_model import Lasso, LogisticRegression
r=np.random.default_rng(0);n=200;z=r.normal(size=n);x=.8*z+.6*r.normal(size=n);y=2*x-3*z+.5*r.normal(size=n)
b=np.linalg.lstsq(np.c_[np.ones(n),x,z],y,rcond=None)[0];Z=np.c_[np.ones(n),z]
M=lambda v:v-Z@np.linalg.lstsq(Z,v,rcond=None)[0];xt,yt=M(x),M(y)
print("ML7#2 simple slope %.3f multiple (b0,bx,bz)=%s FWL %.4f corr(x,z)=%.3f"%(np.polyfit(x,y,1)[0],np.round(b,3),xt@yt/(xt@xt),np.corrcoef(x,z)[0,1]))
for a in [.1,.3]:
    o=[]
    for s in range(20):
        r=np.random.default_rng(s);X=r.normal(size=(40,100));be=np.zeros(100);be[:5]=[3,-2,1.5,2,-1];yy=X@be+.1*r.normal(size=40)
        nz=set(np.flatnonzero(Lasso(alpha=a,max_iter=100000).fit(X,yy).coef_));o.append((len(nz),nz==set(range(5))))
    print("ML7#8 alpha",a,"mean nonzeros",np.mean([t[0] for t in o]),"exact support",np.mean([t[1] for t in o]))
for C in [1,1e2,1e4,1e6]:print("ML8#3 C",C,LogisticRegression(C=C,max_iter=100000,tol=1e-12).fit(np.array([[-2],[-1],[1],[2]]),[0,0,1,1]).coef_[0,0])
