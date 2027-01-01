import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
G=1.0; rc=1.0; nu=1.0
r=np.linspace(1e-3,6,600)
def ranu(r): return np.where(r<rc,G*r/(2*np.pi*rc**2),G/(2*np.pi*r))
def ranw(r): return np.where(r<rc,G/(np.pi*rc**2),0*r)
def lou(r,t): return G/(2*np.pi*r)*(1-np.exp(-r**2/(4*nu*t)))
def low(r,t): return G/(4*np.pi*nu*t)*np.exp(-r**2/(4*nu*t))
fig,ax=plt.subplots(1,2,figsize=(8.4,3.3))
ax[0].plot(r,G/(2*np.pi*r),'k:',label='point vortex')
ax[0].plot(r,ranu(r),'k-',label='Rankine ($r_c=1$)')
for i,t in enumerate([0.1,0.5,2.0]):
    ax[0].plot(r,lou(r,t),color=['r','b','g'][i],ls=fs.LS[i+1],label=r'Lamb--Oseen, $\nu t=%.1f$'%t)
ax[0].set_xlabel(r'$r$'); ax[0].set_ylabel(r'$u_\theta\,(2\pi/\Gamma)$'); ax[0].set_ylim(0,1.3); ax[0].legend(loc='upper right',fontsize=8)
ax[1].plot(r,ranw(r),'k-',label='Rankine')
for i,t in enumerate([0.1,0.5,2.0]):
    ax[1].plot(r,low(r,t),color=['r','b','g'][i],ls=fs.LS[i+1],label=r'$\nu t=%.1f$'%t)
ax[1].set_xlabel(r'$r$'); ax[1].set_ylabel(r'$\omega_z\,/\,(\Gamma)$'); ax[1].set_xlim(0,4); ax[1].legend(fontsize=8)
for t in [0.1,.5,2]:
    rr=np.linspace(0.01,8,20000); u=lou(rr,t); print(t,rr[u.argmax()]/np.sqrt(nu*t),u.max()*2*np.pi)
fs.save(fig,'ch25_vortex_models',params=dict(Gamma=G,rc=rc,nu=nu))
