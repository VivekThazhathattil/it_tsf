import numpy as np, matplotlib.pyplot as plt, figstyle
r=np.linspace(0,1,300)
fig,ax=plt.subplots(1,2,figsize=(7.2,3.2))
for n,ls,c in [(0.5,'-','k'),(1.0,'--','r'),(1.5,'-.','b'),(0.25,':','m')]:
    m=(n+1)/n; u=(3*n+1)/(n+1)*(1-r**m)   # u/Ub
    ax[0].plot(r,u,ls=ls,color=c,label=f'$n={n}$')
ax[0].set_xlabel('$r/R$'); ax[0].set_ylabel('$u/U_b$'); ax[0].legend()
nn=np.linspace(0.2,2,100)
ax[1].plot(nn,(3*nn+1)/nn,'k-',label='$\\dot\\gamma_w R/U_b=(3n+1)/n$')
ax[1].plot(nn,(3*nn+1)/(nn+1),'r--',label='$u_{max}/U_b=(3n+1)/(n+1)$')
ax[1].set_xlabel('flow index $n$'); ax[1].set_ylabel('ratio'); ax[1].legend(); ax[1].set_yscale('log')
fig.tight_layout(); figstyle.save(fig,'ch24_more2_powerlaw')
# numeric check of Q formula
from scipy import integrate
n=0.5;K=2.0;G=100.;R=0.01
u=lambda r: n/(n+1)*(G/(2*K))**(1/n)*R**((n+1)/n)*(1-(r/R)**((n+1)/n))
Q=integrate.quad(lambda r:2*np.pi*r*u(r),0,R)[0]; Qf=np.pi*n/(3*n+1)*(G/(2*K))**(1/n)*R**((3*n+1)/n); print(Q,Qf)
