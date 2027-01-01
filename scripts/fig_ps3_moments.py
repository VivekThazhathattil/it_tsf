import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy import special
x=np.linspace(0,12,2000)
G=lambda x:np.sqrt(2/np.pi)*np.exp(-x**2/2)         # |x| density, unit variance
Lp=lambda x:np.sqrt(2)*np.exp(-np.sqrt(2)*x)        # |x| density of Laplace, unit variance
fig,ax=plt.subplots(figsize=(5.2,3.3))
for q,c in ((2,'k'),(4,'r'),(8,'b')):
    for p,ls,n in ((G,'-','Gaussian'),(Lp,'--','exponential')):
        f=x**q*p(x);f/=np.trapezoid(f,x);ax.plot(x,f,color=c,ls=ls,label=r'%s, $q=%d$'%(n,q) )
ax.set_xlabel(r'$|x|/\sigma$');ax.set_ylabel(r'$|x|^qp(|x|)/\langle|x|^q\rangle$');ax.legend(ncol=2,loc='upper right',fontsize=8);ax.set_ylim(0,0.95)
fig.tight_layout();fs.save(fig,'ch29_ps_moments',params=dict(note='unit variance Gaussian vs Laplace'))
