import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy.integrate import solve_ivp
s,r,b=10.,28.,8/3; S=s+r; Vb=b*S**2/4
f=lambda t,u:[s*(u[1]-u[0]),u[0]*(r-u[2])-u[1],u[0]*u[1]-b*u[2]]
V=lambda u:0.5*(u[0]**2+u[1]**2+(u[2]-S)**2)
fig,ax=plt.subplots(1,3,figsize=(11,4.4))
t=np.linspace(0,12,1200)
for u0,c,l in [((40,-60,150),'k','-'),((-90,60,-100),'r','--'),((5,5,5),'b','-.'),((0,0,1),'c',':')]:
    sol=solve_ivp(f,[0,12],u0,t_eval=t,rtol=1e-9,atol=1e-9); ax[0].semilogy(t,V(sol.y),c=c,ls=l,label=r'$(%g,%g,%g)$'%u0)
ax[0].axhline(Vb,c='m',ls=(0,(5,1,1,1,1,1)),label=r'$\beta(\sigma+\rho)^2/4$'); ax[0].set_xlabel(r'$t$'); ax[0].set_ylabel(r'$V(t)$'); ax[0].legend(fontsize=7,ncol=1)
tt=np.linspace(30,130,60000); sol=solve_ivp(f,[0,130],[1,1,1],t_eval=tt,rtol=1e-9,atol=1e-9)
ax[1].plot(sol.y[0],sol.y[2],'k-',lw=0.3)
th=np.linspace(0,2*np.pi,400); a1=np.sqrt(2*Vb); xe=np.sqrt(b*S**2/4/s)*np.cos(th); ze=S/2+(S/2)*np.sin(th)
ax[1].plot(xe,ze,'r--',label=r'$\dot V=0$ ellipsoid ($y=0$)'); ax[1].plot(a1*np.cos(th),S+a1*np.sin(th),'b-.',label=r'sphere $V=\beta(\sigma+\rho)^2/4$ ($y=0$)'); ax[1].set_aspect('equal'); ax[1].set_xlabel(r'$x$'); ax[1].set_ylabel(r'$z$'); ax[1].legend(fontsize=7,loc='lower center',bbox_to_anchor=(0.5,-0.42))
ax[2].hist(V(sol.y),bins=60,color='0.6',edgecolor='k',lw=0.3); ax[2].axvline(Vb,c='m',ls='--'); ax[2].set_xlabel(r'$V$ on the attractor'); ax[2].set_ylabel('count')
fig.tight_layout(); fs.save(fig,'ch23_note_nb1_lorenzbound',source_data=['solve_ivp Lorenz-63 sigma=10 rho=28 beta=8/3'],params=dict(sigma=s,rho=r,beta=b))
print('Vmax attractor',V(sol.y).max(),'Vb',Vb)
