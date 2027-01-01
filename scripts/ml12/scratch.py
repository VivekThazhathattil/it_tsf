import numpy as np
def ols(X,y,method='qr'):
    if method=='qr': Q,R=np.linalg.qr(X); return np.linalg.solve(R,Q.T@y)
    if method=='normal': return np.linalg.solve(X.T@X,X.T@y)
    if method=='svd': U,s,Vt=np.linalg.svd(X,full_matrices=False); return Vt.T@((U.T@y)/s)
def sigmoid(z): return np.exp(-np.logaddexp(0,-z))
def logloss(w,X,y): z=X@w; return np.mean(np.logaddexp(0,z)-y*z)
def logreg_newton(X,y,lam=0.0,iters=25,tol=1e-10):
    n,p=X.shape; w=np.zeros(p); R=lam*np.eye(p); R[0,0]=0
    for k in range(iters):
        pr=sigmoid(X@w); g=X.T@(pr-y)/n+R@w/n; H=(X*(pr*(1-pr))[:,None]).T@X/n+R/n
        step=np.linalg.solve(H,g); w-=step
        if np.linalg.norm(step)<tol: break
    return w,k+1
def logreg_gd(X,y,lr,iters):
    w=np.zeros(X.shape[1]); 
    for _ in range(iters): w-=lr*X.T@(sigmoid(X@w)-y)/len(y)
    return w
def kmeans(X,k,rng,init='++',iters=300):
    n=len(X)
    if init=='++':
        C=[X[rng.integers(n)]]
        for _ in range(k-1):
            d2=np.min(((X[:,None]-np.array(C)[None])**2).sum(-1),1); C.append(X[rng.choice(n,p=d2/d2.sum())])
        C=np.array(C)
    else: C=X[rng.choice(n,k,replace=False)].copy()
    for it in range(iters):
        d=(X**2).sum(1)[:,None]-2*X@C.T+(C**2).sum(1)[None]; lab=d.argmin(1)
        newC=np.array([X[lab==j].mean(0) if (lab==j).any() else X[rng.integers(n)] for j in range(k)])
        if np.allclose(newC,C): break
        C=newC
    inertia=((X-C[lab])**2).sum(); return C,lab,inertia,it+1
def pca(X,r):
    Xc=X-X.mean(0); U,s,Vt=np.linalg.svd(Xc,full_matrices=False); return Vt[:r],s**2/(len(X)-1),Xc@Vt[:r].T
class MLP:
    def __init__(s,sizes,rng):
        s.W=[rng.standard_normal((a,b))*np.sqrt(2/a) for a,b in zip(sizes[:-1],sizes[1:])]; s.b=[np.zeros(b) for b in sizes[1:]]
    def forward(s,X):
        s.h=[X]; 
        for i,(W,b) in enumerate(zip(s.W,s.b)):
            z=s.h[-1]@W+b; s.h.append(np.tanh(z) if i<len(s.W)-1 else z)
        return s.h[-1]
    def loss(s,X,y):  # softmax CE, y int
        z=s.forward(X); z=z-z.max(1,keepdims=True); lse=np.log(np.exp(z).sum(1)); return np.mean(lse-z[np.arange(len(y)),y])
    def grads(s,X,y):
        z=s.forward(X); z=z-z.max(1,keepdims=True); p=np.exp(z); p/=p.sum(1,keepdims=True)
        d=p; d[np.arange(len(y)),y]-=1; d/=len(y); gW=[None]*len(s.W); gb=[None]*len(s.W)
        for i in range(len(s.W)-1,-1,-1):
            gW[i]=s.h[i].T@d; gb[i]=d.sum(0)
            if i>0: d=(d@s.W[i].T)*(1-s.h[i]**2)
        return gW,gb
def best_split(x,y,K):
    o=np.argsort(x); xs=x[o]; ys=y[o]; n=len(y)
    oh=np.eye(K)[ys]; cl=np.cumsum(oh,0)[:-1]; tot=oh.sum(0); cr=tot-cl
    nl=np.arange(1,n)[:,None]; nr=n-nl
    gl=1-((cl/nl)**2).sum(1); gr=1-((cr/nr)**2).sum(1); imp=(nl[:,0]*gl+nr[:,0]*gr)/n
    valid=xs[1:]>xs[:-1]
    if not valid.any(): return np.inf,None
    imp=np.where(valid,imp,np.inf); i=imp.argmin(); return imp[i],(xs[i]+xs[i+1])/2
class Tree:
    def __init__(s,max_depth=3,min_leaf=1): s.md=max_depth; s.ml=min_leaf
    def fit(s,X,y,K=None): s.K=K or y.max()+1; s.t=s._g(X,y,0); return s
    def _g(s,X,y,d):
        cnt=np.bincount(y,minlength=s.K)
        if d>=s.md or cnt.max()==len(y): return ('leaf',cnt.argmax())
        best=(1-((cnt/len(y))**2).sum()-1e-12,None,None)
        best=(np.inf,None,None); 
        for j in range(X.shape[1]):
            imp,thr=best_split(X[:,j],y,s.K)
            if imp<best[0]: best=(imp,j,thr)
        if best[1] is None: return ('leaf',cnt.argmax())
        _,j,thr=best; m=X[:,j]<=thr
        return ('node',j,thr,s._g(X[m],y[m],d+1),s._g(X[~m],y[~m],d+1))
    def predict(s,X): return np.array([s._p(s.t,x) for x in X])
    def _p(s,t,x):
        while t[0]=='node': t=t[3] if x[t[1]]<=t[2] else t[4]
        return t[1]
