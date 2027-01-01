import numpy as np, matplotlib.pyplot as plt, figstyle as fs
U,g=2.,1.
fig,ax=plt.subplots(1,2,figsize=(8.6,3.5))
a=ax[0]; mu=1.5
kr,ki=np.meshgrid(np.linspace(-2.5,2.5,400),np.linspace(-2.2,1.0,300))
k=kr+1j*ki; w=U*k+1j*(mu-g*k*k)
cs=a.contour(kr,ki,w.imag,levels=np.arange(-6,3,0.5),colors='0.6',linewidths=0.6)
a.contour(kr,ki,w.imag,levels=[0],colors='b',linestyles='-.',linewidths=1.2)
a.axhline(0,color='k',lw=1.4); a.text(1.3,0.06,'real axis',fontsize=8,bbox=dict(fc='w',ec='none',pad=1))
a.axhline(-U/(2*g),color='r',ls='--',lw=1.4); a.plot([0],[-U/(2*g)],'ro',ms=6)
a.text(0.1,-1.15,'saddle $k_0=-iU/2\\gamma$',color='r',fontsize=8,va='bottom',bbox=dict(fc='w',ec='none',pad=1))
a.text(-2.4,-2.12,'blue dash-dot: Im $\\omega(k)=0$',color='b',fontsize=8,bbox=dict(fc='w',ec='none',pad=1))
a.text(-2.4,0.82,'level curves of Im $\\omega(k)$ (grey)',color='0.4',fontsize=8,bbox=dict(fc='w',ec='none',pad=1))
a.set_xlabel(r'Re $k$'); a.set_ylabel(r'Im $k$')
b=ax[1]
om=np.linspace(-1,5,1200)
for mu_,ls,c in ((0.2,'-','k'),(0.5,'--','r'),(0.9,'-.','b')):
    kk=1j*(-U+np.sqrt(U**2-4*g*mu_-4j*g*om+0j))/(2*g)  # branch with Im k>0 for large Im omega (downstream response)
    b.plot(om,-kk.imag,ls=ls,color=c,label=r'$\mu=%.1f$'%mu_)
b.axhline(0,color='0.5',lw=0.6)
b.set_xlabel(r'real frequency $\omega$'); b.set_ylabel(r'spatial growth rate $-k_i$'); b.legend(loc='upper right')
fs.save(fig,'ch27_ps_saddle',params=dict(U=U,gamma=g,mu_left=1.5,mu_right=[0.2,0.5,0.9]))
