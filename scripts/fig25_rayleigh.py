import numpy as np, figstyle as fs, scipy.linalg as sl
import matplotlib.pyplot as plt
# Rayleigh eq for U=tanh y: (U-c)(phi''-a^2 phi)-U'' phi=0; FD generalized eigenproblem
L=20.; n=500; y=np.linspace(-L,L,n); h=y[1]-y[0]; yi=y[1:-1]; m=len(yi)
D2=(np.diag(-2*np.ones(m))+np.diag(np.ones(m-1),1)+np.diag(np.ones(m-1),-1))/h**2
U=np.tanh(yi); Upp=-2*np.tanh(yi)/np.cosh(yi)**2
def growth(al):
    A=np.diag(U)@(D2-al**2*np.eye(m))-np.diag(Upp); B=D2-al**2*np.eye(m)
    ev=sl.eig(A,B,right=False); ev=ev[np.isfinite(ev)]
    return (al*ev.imag).max()
als=np.linspace(0.04,1.0,25); s=np.array([growth(a) for a in als])
i=s.argmax(); print('max growth',s[i],'at alpha',als[i])
fig,ax=plt.subplots(figsize=(4.6,3.2))
ax.plot(als,s,'k-',label='tanh layer (Rayleigh eq.)')
ax.plot(als,als/2*(1)*0+ np.minimum(als/2,1e9)*0,'w-',lw=0)
ax.plot(als,als/2,'r--',label='vortex sheet: $\\alpha\\,\\Delta U/2$')
ax.set_xlabel(r'$\alpha\,\delta_\omega\!\!\ \to$ wavenumber $\alpha$ (units of $1/L_s$)'.replace(r'$\alpha\,\delta_\omega\!\!\ \to$ wavenumber $\alpha$ (units of $1/L_s$)','wavenumber $\\alpha$ (units of $1/L_s$)'))
ax.set_ylabel(r'growth rate $\omega_i$ ($\Delta U/2$ and $L_s$ as units)'.replace(r' ($\Delta U/2$ and $L_s$ as units)','')); ax.set_ylim(0,0.6); ax.legend(fontsize=8)
fs.save(fig,'ch25_rayleigh',params=dict(L=L,n=n))
