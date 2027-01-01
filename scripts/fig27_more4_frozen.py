"""Frozen-eigenvalue trap: x'=A(wt)x with constant stable eigenvalues but growth for fast variation (Markus-Yamabe type matrix)."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy.integrate import solve_ivp
def A(t):
    c,s=np.cos(t),np.sin(t); return np.array([[-1+1.5*c*c,1-1.5*s*c],[-1-1.5*s*c,-1+1.5*s*s]])
def rhs(t,x,w): return w*(A(w*t)@x) if False else A(w*t)@x
B=A(0.); J=np.array([[0,-1.],[1,0]])
def floquet(w):  # exact: in the frame rotating with the matrix, z'=(B+wJ)z has constant coefficients
    return np.linalg.eigvals(B+w*J).real.max()
def direct(w,T=60.):  # growth rate by direct integration of x'=A(wt)x with periodic renormalisation (independent check)
    x=np.array([1.,0.5]); acc=0.; n=int(T)
    for i in range(n):
        x=solve_ivp(rhs,[i,i+1],x,args=(w,),rtol=1e-11,atol=1e-14).y[:,-1]; r=np.hypot(*x); acc+=np.log(r); x=x/r
    return acc/T
if __name__=='__main__':
    ts=np.linspace(0,0.5,6); print('eigs at several t:',[np.round(np.linalg.eigvals(A(t)),6) for t in ts[:3]])
    print('(-1+-i sqrt7)/4 =',(-1+1j*np.sqrt(7))/4)
    sol=solve_ivp(rhs,[0,16],[-1,0],args=(1.,),rtol=1e-11,atol=1e-13,dense_output=True)
    t=np.linspace(0,16,800); X=sol.sol(t); ex=np.exp(t/2)*np.array([-np.cos(t),np.sin(t)])
    print('max |x-exact|',abs(X-ex).max(),'|x(16)|',np.hypot(*X[:,-1]))
    ws=np.logspace(-1.5,1.3,300); mu=np.array([floquet(w) for w in ws]); wd=np.array([0.05,0.15,0.25,0.35,0.5,0.75,1.,1.25,1.5,1.7,1.9,3.,6.]); md=np.array([direct(w) for w in wd]); print('direct vs exact',np.c_[wd,md,[floquet(w) for w in wd]]); 
    print('mu(1)=',floquet(1.),'unstable band',1-2**-.5,1+2**-.5)
    fig,ax=plt.subplots(1,2,figsize=(9.4,3.4))
    ax[0].semilogy(t,np.hypot(*X),'k-',label=r'$|\mathbf{x}(t)|$, $\omega=1$')
    ax[0].semilogy(t,np.exp(-t/4),'r--',label=r'$\mathrm{e}^{-t/4}$ (frozen-eigenvalue prediction)')
    ax[0].semilogy(t,np.exp(t/2),'b-.',label=r'$\mathrm{e}^{t/2}$ (exact envelope)')
    ax[0].set_xlabel(r'time $t$'); ax[0].set_ylabel(r'$|\mathbf{x}|$'); ax[0].legend(loc='upper center',fontsize=8); ax[0].set_ylim(1e-3,1e5)
    ax[1].semilogx(ws,mu,'k-'); ax[1].semilogx(wd,md,'ko',mfc='none',ms=4); ax[1].axhline(0,color='grey',lw=.6); ax[1].axhline(-0.25,color='r',ls='--',lw=1); ax[1].axhline(0.5,color='b',ls='-.',lw=1)
    ax[1].set_xlabel(r'rotation rate $\omega$ of the matrix'); ax[1].set_ylabel(r'Floquet growth rate $\mu(\omega)$')
    ax[1].text(0.035,-0.2,r'$-1/4$ (frozen)',color='r'); ax[1].text(0.035,0.43,r'$+1/2$ (at $\omega=1$)',color='b')
    ax[0].text(.03,.9,'(a)',transform=ax[0].transAxes); ax[1].text(.9,.85,'(b)',transform=ax[1].transAxes)
    fig.tight_layout(); fs.save(fig,'ch27_more4_frozen',params=dict(rtol=1e-11))
