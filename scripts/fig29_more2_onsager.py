"""Coarse-grained energy flux of Burgers flow (Gaussian filter of width ell): smooth profile (flux ~ ell^2) versus sawtooth with a shock (flux ~ const)."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy.optimize import brentq
N=2**17; Lx=1.; x=np.arange(N)*Lx/N; kk=2*np.pi*np.fft.fftfreq(N,Lx/N)
def flux(u,ell):
    Gh=np.exp(-kk**2*ell**2/2); f=lambda a: np.real(np.fft.ifft(Gh*np.fft.fft(a))); ub=f(u); tau=f(u*u)-ub**2; ubx=np.real(np.fft.ifft(1j*kk*np.fft.fft(ub))); return np.mean(-0.5*ubx*tau)
delta=1e-4; xc=np.where(x>Lx/2,x-Lx,x); u_saw=xc/Lx-0.5*np.tanh(xc/delta); du=1.; eps_s=du**3/12/Lx
A=0.5; tb=1/(A*2*np.pi); t=0.8*tb   # smooth profile just before breaking: x=x0+t*A*sin(2 pi x0)
x0=np.linspace(0,1,N,endpoint=False); xs=x0+t*A*np.sin(2*np.pi*x0); us=A*np.sin(2*np.pi*x0)
u_sm=np.interp(x,np.concatenate([xs-1,xs,xs+1]),np.concatenate([us,us,us]))
ells=np.logspace(-4,-0.7,40); F1=np.array([flux(u_saw,l) for l in ells])/eps_s; F2=np.array([flux(u_sm,l) for l in ells])/eps_s
print('shock plateau at ell=3e-3:',F1[np.argmin(abs(ells-3e-3))],'; smooth: F/ell^2 at small ell',F2[0]/ells[0]**2,F2[3]/ells[3]**2)
ux=np.gradient(u_sm,x); print('smooth: max|u_x|',abs(ux).min(),'predicted coefficient -0.5<ux^3>/eps_s',-0.5*np.mean(ux**3)/eps_s)
fig,ax=plt.subplots(1,2,figsize=(8.8,3.4))
ax[0].plot(x,u_saw,'k-',label='sawtooth with a shock'); ax[0].plot(x,u_sm,'r--',label=r'smooth ($t=0.8\,t_b$)'); ax[0].set_xlabel(r'$x/L$'); ax[0].set_ylabel(r'$u$'); ax[0].legend(fontsize=8,loc='upper right')
ax[1].loglog(ells,F1,'k-',label=r'shock: $\Pi_\ell/\varepsilon$'); ax[1].loglog(ells,np.maximum(F2,1e-12),'r--',label=r'smooth: $\Pi_\ell/\varepsilon_{\rm shock}$'); ax[1].loglog(ells,(F2[0]/ells[0]**2)*ells**2,'b-.',lw=0.9,label=r'$\propto\ell^2$')
ax[1].axhline(1,color='grey',ls=':',lw=0.8); ax[1].axvline(delta,color='grey',ls=':',lw=0.8); ax[1].set_ylim(1e-8,3); ax[1].set_xlabel(r'filter width $\ell/L$'); ax[1].set_ylabel('flux'); ax[1].legend(fontsize=7,loc='lower right')
fig.subplots_adjust(wspace=0.3); fs.save(fig,'ch29_more2_onsager',params=dict(delta=delta,N=N))
