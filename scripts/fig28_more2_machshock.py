"""Weak shock limit: strength, entropy jump and Mach-wave limit; gamma=1.4."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
g=1.4
def jumps(M):
    p=1+2*g/(g+1)*(M**2-1); r=(g+1)*M**2/((g-1)*M**2+2); T=p/r; ds=np.log(T)-(g-1)*np.log(r)  # ds/c_v ... use ds/R = ln(p/r^g)/(g-1)
    dsR=np.log(p/r**g)/(g-1); M2=np.sqrt((1+(g-1)/2*M**2)/(g*M**2-(g-1)/2)); return p,r,dsR,M2
eps=np.logspace(-3,0,200); M=1+eps; p,r,ds,M2=jumps(M)
c3=2*g/(3*(g+1)**2)*(M**2-1)**3
for e in (0.01,0.05,0.2,1.0): P,Rr,D,M2_=jumps(1+e); print(e,'dp/p',P-1,'drho/rho',Rr-1,'ds/R',D,'cubic',2*g/(3*(g+1)**2)*((1+e)**2-1)**3,'ratio',D/(2*g/(3*(g+1)**2)*((1+e)**2-1)**3),'M2',M2_)
fig,ax=plt.subplots(1,2,figsize=(8.8,3.4))
ax[0].loglog(eps,p-1,'k-',label=r'$\Delta p/p_1$'); ax[0].loglog(eps,r-1,'r--',label=r'$\Delta\rho/\rho_1$'); ax[0].loglog(eps,ds,'b-.',label=r'$\Delta s/R$'); ax[0].loglog(eps,c3,'c:',label=r'$\frac{2\gamma}{3(\gamma+1)^2}(M_1^2-1)^3$')
ax[0].loglog(eps,eps*2*g/(g+1)*2,'g:',lw=0.8,label=r'slope 1'); ax[0].set_xlabel(r'$M_1-1$'); ax[0].set_ylabel('jump'); ax[0].legend(fontsize=7,loc='upper left')
M=np.linspace(1,5,300); p,r,ds,M2=jumps(M)
ax[1].plot(M,ds,'k-',label=r'$\Delta s/R$'); ax[1].plot(M,1-M2,'r--',label=r'$1-M_2$'); ax[1].plot(M,1-np.exp(-ds),'b-.',label=r'$1-p_{02}/p_{01}$'); ax[1].set_xlabel(r'upstream Mach number $M_1$'); ax[1].set_ylabel('entropy and total-pressure loss'); ax[1].legend(fontsize=8)
fig.subplots_adjust(wspace=0.28); fs.save(fig,'ch28_more2_machshock',params=dict(gamma=g))
