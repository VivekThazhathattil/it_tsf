import numpy as np
from numpy.polynomial import legendre as Lg
rng=np.random.default_rng(11); yg=np.linspace(0,1,201); xf=np.linspace(0,1,401); ell=0.2
Kc=np.exp(-(xf[:,None]-xf[None,:])**2/(2*ell**2))+1e-8*np.eye(len(xf)); Lc=np.linalg.cholesky(Kc)
def sample(n): return (Lc@rng.normal(size=(len(xf),n))).T
def G_lin(U): # int_0^y u dx, trapezoid on fine grid, sampled at yg
    c=np.cumsum((U[:,1:]+U[:,:-1])/2*np.diff(xf),axis=1); c=np.hstack([np.zeros((len(U),1)),c]); return c[:,::2]
def G_nl(U): return G_lin(U**2)
Utr=sample(2000); Ute=sample(500)
def trunk(p): return Lg.legvander(2*yg-1,p-1)             # (201,p)
def run(G,m,p,nl=False,nf=400,lam=1e-6):
    idx=np.linspace(0,len(xf)-1,m).astype(int); S=lambda U:U[:,idx]
    Ytr=G(Utr); Yte=G(Ute); T=trunk(p)
    Ctr=Ytr@np.linalg.pinv(T).T; # best p-term coefficients (projection) -> targets of the branch net
    proj=lambda Y: Y@np.linalg.pinv(T).T@T.T
    if not nl: A=S(Utr); W=np.linalg.solve(A.T@A+lam*np.eye(m),A.T@Ctr); pred=lambda U:S(U)@W@T.T
    else:
        Wr=rng.normal(size=(m,nf))/np.sqrt(m)*2.5; br=rng.uniform(-1,1,nf); Phi=lambda U:np.tanh(S(U)@Wr+br)
        A=Phi(Utr); W=np.linalg.solve(A.T@A+1e-4*np.eye(nf),A.T@Ctr); pred=lambda U:Phi(U)@W@T.T
    rel=lambda P,Y: np.sqrt(np.mean(np.sum((P-Y)**2,1))/np.mean(np.sum(Y**2,1)))
    return rel(pred(Ute),Yte), rel(proj(Yte),Yte)
print('linear operator G(u)=int_0^y u (GRF length 0.2), linear branch: test rel err (and best p-term projection error)')
for m in (4,8,16,32): print(' sensors m=%2d, p=12:'%m,' %.2e (proj %.1e)'%run(G_lin,m,12))
for p in (2,4,8,16): print(' sensors m=32, p=%2d:'%p,' %.2e (proj %.1e)'%run(G_lin,32,p))
print('nonlinear operator G(u)=int_0^y u^2, random-feature tanh branch (400 features), 2000 training pairs')
for m in (4,8,16,32): print(' sensors m=%2d, p=12:'%m,' %.2e (proj %.1e)'%run(G_nl,m,12,nl=True))
print('nonlinear operator G(u)=int_0^y u^2: branch with random tanh features (scale 0.3, 1000 features, ridge 1e-3) vs quadratic-polynomial features, 2000 training pairs')
Y=G_nl(Utr); Yt=G_nl(Ute); T=trunk(12); C=Y@np.linalg.pinv(T).T
rel=lambda P: np.sqrt(np.mean(np.sum((P-Yt)**2,1))/np.mean(np.sum(Yt**2,1)))
for m in (4,8,16):
    idx=np.linspace(0,len(xf)-1,m).astype(int); S=lambda U:U[:,idx]
    Wr=rng.normal(size=(m,1000))*0.3; br=rng.normal(size=1000)*0.3; Phi=lambda U:np.tanh(S(U)@Wr+br)
    A=Phi(Utr); W=np.linalg.solve(A.T@A+1e-3*np.eye(1000),A.T@C); e1=rel(Phi(Ute)@W@T.T)
    iu=np.triu_indices(m); Q=lambda U:np.hstack([np.ones((len(U),1)),S(U),(S(U)[:,:,None]*S(U)[:,None,:])[:,iu[0],iu[1]]])
    A=Q(Utr); W=np.linalg.solve(A.T@A+1e-8*np.eye(A.shape[1]),A.T@C); e2=rel(Q(Ute)@W@T.T)
    print(' m=%2d  tanh features %.3f   quadratic features %.2e   (number of quadratic features %d)'%(m,e1,e2,A.shape[1]))
