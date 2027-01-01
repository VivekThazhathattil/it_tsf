import numpy as np, matplotlib.pyplot as plt, figstyle as fs
a=np.sqrt(2**0.25-1); m=lambda q:((1+a)**q+(1-a)**q)/2
ex=np.log2(m(4/3)/m(2/3)**2); s=0.75*np.log2(m(4))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
for Re,c,ls in ((1e3,'r','--'),(1e6,'k','-')):
    r=np.logspace(np.log10(Re**-0.75),0,100)       # r/L from eta/L to L
    ax[0].loglog(r,3*r**(-ex),color=c,ls=ls,label=r'$Re=10^{%d}$'%np.log10(Re))
    ax[0].loglog([r[0]/10,r[0]],[3*r[0]**(-ex)]*2,color=c,ls=ls)
ax[0].axhline(3,color='b',ls='-.',lw=1,label='Gaussian: 3')
ax[0].set_xlabel(r'$r/L$');ax[0].set_ylabel(r'flatness of $\delta u_r$');ax[0].legend(loc='upper right')
Re=np.logspace(2,7,50);n=0.75*np.log2(Re)
ax[1].loglog(Re,m(4)**n,'k-',label=r'$\langle\varepsilon_\eta^4\rangle/\langle\varepsilon\rangle^4$')
ax[1].loglog(Re,m(2)**n,'r--',label=r'$\langle\varepsilon_\eta^2\rangle/\langle\varepsilon\rangle^2$')
ax[1].loglog(Re,0.02*Re**s,'b-.',lw=1,label=r'slope $s=%.2f$'%s)
ax[1].set_xlabel(r'$Re$');ax[1].set_ylabel('dissipation moment ratio');ax[1].legend(loc='upper left')
fig.tight_layout();fs.save(fig,'ch29_ps_cascade',params=dict(mu=0.1875,a=a,note='binomial cascade, L/eta=Re^(3/4)'))
