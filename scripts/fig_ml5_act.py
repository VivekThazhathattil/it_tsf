"""ML5: activation functions (a) and their derivatives (b)."""
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
from scipy.special import erf
z=np.linspace(-4,4,801);sig=lambda z:1/(1+np.exp(-z))
gelu=lambda z:0.5*z*(1+erf(z/np.sqrt(2)))
F={'sigmoid':(sig,lambda z:sig(z)*(1-sig(z))),'tanh':(np.tanh,lambda z:1-np.tanh(z)**2),'ReLU':(lambda z:np.maximum(z,0),lambda z:(z>0)*1.),
 'leaky ReLU':(lambda z:np.where(z>0,z,0.1*z),lambda z:np.where(z>0,1,0.1)),'ELU':(lambda z:np.where(z>0,z,np.exp(z)-1),lambda z:np.where(z>0,1,np.exp(z))),
 'GELU':(gelu,lambda z:np.gradient(gelu(z),z))}
fig,ax=plt.subplots(1,2,figsize=(10,3.5))
for (n,(f,d)),c,ls in zip(F.items(),'k r b c m g'.split(),fs.LS):
    ax[0].plot(z,f(z),c=c,ls=ls,label=n);ax[1].plot(z,d(z),c=c,ls=ls,label=n)
ax[0].set_ylim(-1.5,3);ax[1].set_ylim(-0.3,1.3)
for a,l in zip(ax,['(a)','(b)']):a.set_xlabel('pre-activation $z$');a.text(0.9,0.06,l,transform=a.transAxes)
ax[0].set_ylabel(r'$\phi(z)$');ax[1].set_ylabel(r"$\phi'(z)$");ax[0].legend(loc='upper left',ncol=2,fontsize=8)
fs.save(fig,'ch34_ml_act',source_data=['analytic'],params=dict(leaky_slope=0.1))
