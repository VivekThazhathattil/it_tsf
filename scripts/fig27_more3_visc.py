"""Interview question: viscosity both destabilises and stabilises plane Poiseuille flow: omega_i against Re at fixed alpha (Orr-Sommerfeld)."""
import numpy as np, scipy.linalg as sl, matplotlib.pyplot as plt, figstyle as fs
def cheb(N):
    x=np.cos(np.pi*np.arange(N+1)/N); c=np.hstack([2,np.ones(N-1),2])*(-1)**np.arange(N+1)
    X=np.tile(x,(N+1,1)).T; dX=X-X.T; D=np.outer(c,1/c)/(dX+np.eye(N+1)); D-=np.diag(D.sum(1)); return D,x
N=110; D,y=cheb(N); D2=D@D; D4=D2@D2; I=np.eye(N+1); U=1-y**2; Upp=-2*np.ones(N+1)
def om(al,Re):
    L=D2-al**2*I; A=(np.diag(U)@L-np.diag(Upp)-(D4-2*al**2*D2+al**4*I)/(1j*al*Re)).astype(complex); B=L.astype(complex)
    for r,row in ((0,I[0]),(N,I[N]),(1,D[0]),(N-1,D[N])): A[r]=row; B[r]=0
    w,v=sl.eig(A,B); ok=np.isfinite(w)&(abs(w)<3); w=w[ok]; return al*w[np.argmax(w.imag)]
if __name__=='__main__':
    Re=np.logspace(3.2,5.5,26); fig,ax=plt.subplots(figsize=(5.2,3.4))
    for a,ls,c in zip((0.8,0.9,1.0),('-','--','-.'),'krb'):
        w=np.array([om(a,R) for R in Re]); ax.semilogx(Re,w.imag*1e3,c+ls,label=r'$\alpha=%.1f$'%a)
        i=np.argmax(w.imag); print(a,Re[i],w[i].imag,'ends',w[0].imag,w[-1].imag,'unstable band',Re[w.imag>0][[0,-1]] if (w.imag>0).any() else None)
    ax.axhline(0,color='grey',lw=.6); ax.set_xlabel(r'Reynolds number $\mathrm{Re}=U_{cl}h/\nu$'); ax.set_ylabel(r'$\omega_i h/U_{cl}\ (\times10^{3})$'); ax.legend(); ax.set_ylim(-8,8)
    fs.save(fig,'ch27_more3_visc',params=dict(N=N))

