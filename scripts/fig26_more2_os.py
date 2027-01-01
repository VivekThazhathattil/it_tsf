import numpy as np, matplotlib.pyplot as plt, figstyle, scipy.linalg as sl
N=96
def cheb(N):
    x=np.cos(np.pi*np.arange(N+1)/N); c=np.hstack([2,np.ones(N-1),2])*(-1)**np.arange(N+1)
    X=np.tile(x,(N+1,1)).T; dX=X-X.T; D=np.outer(c,1/c)/(dX+np.eye(N+1)); D-=np.diag(D.sum(1)); return D,x
D,y=cheb(N); D2=D@D; D4=D2@D2; I=np.eye(N+1)
def maxci(a,Re):
    U=1-y**2; Upp=-2*np.ones_like(y)
    L=D2-a**2*I
    A=-(1j*a*np.diag(U))@L+1j*a*np.diag(Upp)+(D4-2*a**2*D2+a**4*I)/Re   # d/dt L phi = A phi
    B=L.astype(complex)
    A=A.astype(complex)
    # BC phi=0, phi'=0 at both walls: replace rows 0,1,N-1,N
    A[[0,N]]=0;B[[0,N]]=0;A[0,0]=1;A[N,N]=1
    A[1]=0;B[1]=0;A[1]=D[0];A[N-1]=0;B[N-1]=0;A[N-1]=D[N]
    lam=sl.eigvals(A,B); lam=lam[np.isfinite(lam)&(abs(lam)<200)]; w=1j*lam/a; return w.imag.max(), w
ci,_=maxci(1.02,5772.22); print('ci at critical',ci)
ci,w=maxci(1.0,10000.); print('Re=1e4 a=1 ci',ci,'c',w[w.imag.argmax()])
Re_l=np.logspace(3.6,5,40); al=np.linspace(0.4,1.4,45)
Z=np.array([[maxci(a,R)[0] for R in Re_l] for a in al])
fig,ax=plt.subplots(1,2,figsize=(7.2,3.3))
cs=ax[0].contour(Re_l,al,Z,levels=[0],colors='k'); ax[0].set_xscale('log')
ax[0].contour(Re_l,al,Z,levels=[0.001,0.002,0.004],colors=['r','b','m'],linestyles=['--','-.',':'])
ax[0].set_xlabel('Reynolds number $\\mathrm{Re}=U_cH/\\nu$'); ax[0].set_ylabel('streamwise wavenumber $\\alpha H$')
# eigenvalue spectrum at Re=10000,alpha=1
_,w=maxci(1.0,10000.); ax[1].plot(w.real,w.imag,'k.',ms=3); ax[1].set_xlabel('$c_r$'); ax[1].set_ylabel('$c_i$'); ax[1].set_xlim(0,1); ax[1].set_ylim(-1,0.1)
ax[1].axhline(0,color='r',ls='--',lw=0.8)
fig.tight_layout(); figstyle.save(fig,'ch26_more2_os',params=dict(N=N))
for R in [5700,5772.22,5850]: print(R,maxci(1.0206,R)[0])
for a in [0.9,1.1]: print('alpha',a,[round(maxci(a,R)[0],5) for R in [5800,6500,8000]])
