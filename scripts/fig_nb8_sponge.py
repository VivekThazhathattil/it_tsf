import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
# 1D linear acoustics p_t+u_x=-s p, u_t+p_x=-s u, c=1, staggered leapfrog, rigid wall (u=0) at x=L, sponge on x>L-d
L=10.; N=1000; h=L/N; dt=0.5*h
xp=(np.arange(N)+0.5)*h; xu=np.arange(N+1)*h
def run(smax,d,T,snaps=()):
    sp=lambda x: smax*np.clip((x-(L-d))/d,0,None)**2 if d>0 else 0*x
    sP,sU=sp(xp),sp(xu); p=np.exp(-((xp-3.)/0.4)**2); u=np.exp(-((xu-3.)/0.4)**2)
    out={}; nt=int(round(T/dt)); sn={int(round(t/dt)):t for t in snaps}
    for n in range(1,nt+1):
        u[1:-1]=(u[1:-1]*(1-0.5*dt*sU[1:-1])-dt*(p[1:]-p[:-1])/h)/(1+0.5*dt*sU[1:-1]); u[0]=0;u[-1]=0
        p=(p*(1-0.5*dt*sP)-dt*(u[1:]-u[:-1])/h)/(1+0.5*dt*sP)
        if n in sn: out[sn[n]]=p.copy()
    return p,out
d=3.; T=12.
_,A=run(0,0,T,snaps=(2.,T)); _,B=run(20.,d,T,snaps=(2.,T))
# at T=13 the right-going pulse (started x=6, half amplitude) has hit the wall at t=4 and returned to x~L-(13-4)=1... ; left half has reflected at x=0 (wall u=0 there too)
fig,ax=plt.subplots(1,2,figsize=(8.4,3.3))
ax[0].plot(xp,A[2.],'k-',label=r'$t=2$ (both runs)')
ax[0].plot(xp,A[T],'r--',label=r'$t=12$, rigid wall')
ax[0].plot(xp,B[T],'b-.',label=r'$t=12$, sponge')
ax[0].axvspan(L-d,L,color='0.9'); ax[0].set_xlabel(r'$x$'); ax[0].set_ylabel(r'pressure $p$'); ax[0].legend(loc='upper left',fontsize=8)
# reflection coefficient: peak |p| of the returning pulse, measured when it is at x<L-d, vs sigma_max
sm=np.array([0.,0.5,1,2,3,4,6,8,12]);
def Rmeas(smax,d):
    p,o=run(smax,d,12.,snaps=(12.,)); q=o[12.]
    return np.max(np.abs(q[xp<L-d-0.3]))
cols=['k','r','b']; 
for dd,c,ls in ((1.,'r','--'),(3.,'b','-.'),(0.,'k','-')):
    pass
for dd,c,ls in ((1.5,'r','--'),(3.,'b','-.')):
    R=[max(Rmeas(s,dd),1e-8) for s in sm]
    ax[1].semilogy(sm*dd/3,R,c+ls,marker='o',ms=3,label=r'numerical, $d=%.1f$'%dd)
z=np.linspace(0,12,100); ax[1].semilogy(z,np.exp(-2*z),'k:',label=r'$\exp(-2\sigma_{\max}d/3c)$')
ax[1].set_xlabel(r'$\sigma_{\max}d/(3c)$'); ax[1].set_ylabel(r'reflected amplitude / incident'); ax[1].set_ylim(1e-7,2); ax[1].legend(fontsize=8)
fig.tight_layout(); fs.save(fig,'ch15_note_sponge',source_data=['analytic + 1D staggered leapfrog simulation'],params=dict(L=L,N=N,smax=20,d=d))
print('R values',[(s,round(Rmeas(s,3.),8),round(float(np.exp(-2*s)),8)) for s in sm])
