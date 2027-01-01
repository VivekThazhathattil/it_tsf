"""Exam problem: viscous (Orr-Sommerfeld) and inviscid (Rayleigh) growth of the tanh mixing layer U=tanh(y/delta)."""
import numpy as np, scipy.linalg as sl, matplotlib.pyplot as plt, figstyle as fs
def cheb(N):
    x=np.cos(np.pi*np.arange(N+1)/N); c=np.hstack([2,np.ones(N-1),2])*(-1)**np.arange(N+1)
    X=np.tile(x,(N+1,1)).T; dX=X-X.T; D=np.outer(c,1/c)/(dX+np.eye(N+1)); D-=np.diag(D.sum(1)); return D,x
def mode(al,Re,N=220,Y=12.):
    D,s=cheb(N); y=Y*s; D=D/Y; D2=D@D; D4=D2@D2; I=np.eye(N+1); U=np.tanh(y); Upp=-2*np.tanh(y)/np.cosh(y)**2
    L=D2-al**2*I
    if Re is None: A=np.diag(U)@L-np.diag(Upp); B=L.astype(complex)
    else: A=np.diag(U)@L-np.diag(Upp)-(D4-2*al**2*D2+al**4*I)/(1j*al*Re); B=L.astype(complex)
    A=A.astype(complex); rows=((0,I[0]),(N,I[N])) if Re is None else ((0,I[0]),(N,I[N]),(1,D[0]),(N-1,D[N]))
    for r,row in rows: A[r]=row; B[r]=0
    w,v=sl.eig(A,B); ok=np.isfinite(w)&(abs(w)<3); w=w[ok]; return al*w[np.argmax(w.imag)]
al=np.linspace(0.1,0.95,30); res=[None,500,100,30]
fig,ax=plt.subplots(1,2,figsize=(8.8,3.4)); out={}
for Re,ls,c in zip(res,['-','--','-.',':'],'krbc'):
    w=np.array([mode(a,Re) for a in al]); g=al*w.imag/al if False else w.imag
    ax[0].plot(al,np.maximum(g,0),c+ls,label='inviscid' if Re is None else r'$\mathrm{Re}_\delta=%d$'%Re); out[Re]=(w.imag.max(),al[np.argmax(w.imag)])
    print(Re,out[Re])
ax[0].set_xlabel(r'wavenumber $\alpha\delta$'); ax[0].set_ylabel(r'growth rate $\omega_i\delta/U_0$'); ax[0].legend()
Rl=np.array([2,3,4,6,8,12,20,40,100,300,1000]); wm=[]
for R in Rl:
    a=np.linspace(0.1,0.8,15); wm.append(max(mode(x,R).imag for x in a))
ax[1].semilogx(Rl,wm,'k-o',ms=3); ax[1].axhline(out[None][0],color='r',ls='--'); ax[1].axhline(0,color='grey',lw=.6)
ax[1].set_xlabel(r'$\mathrm{Re}_\delta=U_0\delta/\nu$'); ax[1].set_ylabel(r'$\max_\alpha\,\omega_i\delta/U_0$')
print(list(zip(Rl,np.round(wm,4))))
from scipy.optimize import minimize_scalar
for R in (None,1000,100,30,10):
    r=minimize_scalar(lambda a:-mode(a,R).imag,bounds=(0.1,0.7),method='bounded',options=dict(xatol=1e-4)); print('opt',R,r.x,-r.fun)
fig.subplots_adjust(wspace=0.3); fs.save(fig,'ch27_more3_mixing',params=dict(profile='tanh'))
