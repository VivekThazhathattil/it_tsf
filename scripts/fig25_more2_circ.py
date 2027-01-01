import numpy as np, matplotlib.pyplot as plt, figstyle
from scipy.special import expm1
r=np.linspace(0,3,400)
fig,ax=plt.subplots(1,2,figsize=(7.2,3.2))
# Rankine rc=1: Gamma(r)/Gamma_inf = r^2 (r<1), 1 (r>1)
ax[0].plot(r,np.minimum(r,1)**2,'k-',label='Rankine, $r_c=1$')
ax[0].plot(r,0*r+1,'k:',lw=0.8)
for t,ls,c in [(0.05,'--','r'),(0.2,'-.','b'),(1.0,':','m')]:
    ax[0].plot(r,-expm1(-r**2/(4*t)),ls=ls,color=c,label=f'Lamb--Oseen, $\\nu t={t}$')
ax[0].set_xlabel('loop radius $r/r_c$'); ax[0].set_ylabel('$\\Gamma(r)/\\Gamma_\\infty$'); ax[0].set_ylim(0,1.7); ax[0].legend(fontsize=8,loc='upper left')
# vorticity of the same flows, all with Gamma_inf = pi r_c^2 (so Rankine omega=1)
ax[1].plot(r,(r<1)*1.0,'k-',label='Rankine')
for t,ls,c in [(0.05,'--','r'),(0.2,'-.','b'),(1.0,':','m')]:
    ax[1].plot(r,np.exp(-r**2/(4*t))/(4*t),ls=ls,color=c,label=f'$\\nu t={t}$')
ax[1].legend(fontsize=8)
ax[1].set_xlabel('radius $r/r_c$'); ax[1].set_ylabel('$\pi r_c^2\,\omega/\Gamma_\infty$')
figstyle.save(fig,'ch25_more2_circ')
