import numpy as np
from numpy.polynomial import chebyshev as C
# -eps u'' + u = 1 on (0,1), u(0)=u(1)=0 (boundary layers); trial space Chebyshev polynomials degree<=N; residual loss weighted vs BC loss
eps=1e-4; N=16; ex=lambda x:1-np.cosh((x-.5)/np.sqrt(eps))/np.cosh(.5/np.sqrt(eps))
def Bm(x,der):
    s=2*x-1; M=np.zeros((len(x),N+1))
    for k in range(N+1):
        c=np.zeros(N+1); c[k]=1; M[:,k]=C.chebval(s,C.chebder(c,der) if der else c)*2**der
    return M
xs=np.linspace(0,1,201); xt=np.linspace(0,1,4001); A=-eps*Bm(xs,2)+Bm(xs,0); b=np.ones_like(xs); xe=np.array([0.,1.]); Bb=Bm(xe,0)
res={}
for lam in [1e-6,1e-4,1e-2,1,1e2,1e4]:
    M=np.vstack([A,np.sqrt(lam)*Bb]); r=np.concatenate([b,np.zeros(2)]); c=np.linalg.lstsq(M,r,rcond=None)[0]; u=Bm(xt,0)@c
    print('lam %.0e  max|BC| %.2e  rms resid %.2e  L2 err %.3e  max err %.3e'%(lam,np.abs(Bb@c).max(),np.sqrt(np.mean((A@c-b)**2)),np.sqrt(np.mean((u-ex(xt))**2)),np.abs(u-ex(xt)).max()))
# hard constraint u = x(1-x) N(x): deg N-2 poly
Nh=N-2
def Bk(x):
    s=2*x-1; return np.array([x*(1-x)*C.chebval(s,np.eye(Nh+1)[k]) for k in range(Nh+1)]).T
def Bk2(x,h=1e-4): return (Bk(x+h)-2*Bk(x)+Bk(x-h))/h**2
Ah=-eps*Bk2(xs)+Bk(xs); c=np.linalg.lstsq(Ah,b,rcond=None)[0]; u=Bk(xt)@c
print('hard: u(0),u(1)=%.1e,%.1e rms resid %.2e L2 err %.3e max err %.3e'%(u[0],u[-1],np.sqrt(np.mean((Ah@c-b)**2)),np.sqrt(np.mean((u-ex(xt))**2)),np.abs(u-ex(xt)).max()))
c0=np.zeros(N+1); gr=2*A.T@(A@c0-b)/len(xs); gb=2*Bb.T@(Bb@c0)
print('grad norm res (at c=0) %.2e; bc: (zero at c=0)'%np.linalg.norm(gr))
c1=np.linalg.lstsq(A,b,rcond=None)[0]; print('pure residual fit: BC violation',np.abs(Bb@c1).max())
