from figstyle import *
rho=np.linspace(0,0.995,300); Ib=-0.5*np.log2(1-rho**2)
tau=np.linspace(0.01,5,300); r=np.exp(-tau); Il=-0.5*np.log2(1-r**2)
rng=np.random.default_rng(3); N=10**6; z=rng.standard_normal((2,N)); x=z[0]; y=0.8*z[0]+0.6*z[1]
H,_,_=np.histogram2d(x,y,bins=40,range=[[-4,4],[-4,4]]); P=H/H.sum(); Px=P.sum(1,keepdims=True); Py=P.sum(0,keepdims=True); m=P>0
print('plug-in MI bits',(P[m]*np.log2(P[m]/(Px@Py)[m])).sum(),'theory',-0.5*np.log2(1-0.64))
for t in (1,2,3): print('tau',t,'I',-0.5*np.log2(1-np.exp(-2*t)),'rho^2/(2 ln2)',np.exp(-2*t)/(2*np.log(2)))
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].plot(rho,Ib,'k',label=r'$-\frac{1}{2}\log_2(1-\rho^2)$'); ax[0].plot(rho,rho**2/(2*np.log(2)),'r--',label=r'$\rho^2/(2\ln 2)$'); ax[0].set_ylim(0,3); ax[0].set_xlabel(r'correlation coefficient $\rho$'); ax[0].set_ylabel(r'$I(X;Y)$ [bits]'); ax[0].legend(fontsize=7.5,loc='upper left')
ax[1].semilogy(tau,r,'k',label=r'correlation $\rho(\tau)$'); ax[1].semilogy(tau,Il,'r--',label=r'mutual information $I(\tau)$ [bits]'); ax[1].semilogy(tau,r**2/(2*np.log(2)),'b:',lw=1.2,label=r'$\rho^2/(2\ln2)$')
ax[1].set_ylim(1e-5,10); ax[1].set_xlabel(r'time lag $\tau/T$'); ax[1].set_ylabel(r'$\rho$ or $I$'); ax[1].legend(fontsize=7.5,loc='lower left')
fig.tight_layout(); save(fig,'ch03_more2_gaussmi')
