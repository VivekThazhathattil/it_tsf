"""ch02 jq: forward versus reverse KL fit of a Gaussian to a bimodal target."""
import numpy as np, figstyle as fs
from scipy import stats, optimize
import matplotlib.pyplot as plt
xs=np.linspace(-15,15,60001);dx=xs[1]-xs[0]
P=0.5*stats.norm.pdf(xs,-3,1)+0.5*stats.norm.pdf(xs,3,1)
def KL(p,q):
    m=p>1e-300;return np.sum(p[m]*np.log(p[m]/np.maximum(q[m],1e-300)))*dx
a=optimize.minimize(lambda t:KL(P,stats.norm.pdf(xs,t[0],np.exp(t[1]))),[0.5,1.0],method='Nelder-Mead').x
b=optimize.minimize(lambda t:KL(stats.norm.pdf(xs,t[0],np.exp(t[1])),P),[2.5,0.0],method='Nelder-Mead').x
fig,ax=plt.subplots(figsize=(5.2,3.2))
ax.plot(xs,P,'k-',label=r'target $P$ (two modes)')
ax.plot(xs,stats.norm.pdf(xs,a[0],np.exp(a[1])),'r--',label=r'$\min D(P\|Q)$: $\mu=%.1f$, $\sigma^2=%.1f$'%(a[0],np.exp(2*a[1])))
ax.plot(xs,stats.norm.pdf(xs,b[0],np.exp(b[1])),'b-.',label=r'$\min D(Q\|P)$: $\mu=%.1f$, $\sigma=%.2f$'%(b[0],np.exp(b[1])))
ax.set_xlim(-10,10);ax.set_ylim(0,0.65);ax.set_xlabel('$x$');ax.set_ylabel('density');ax.legend(loc='upper left',fontsize=8)
fig.tight_layout();print(fs.save(fig,'ch02_jq_fwdrev',params=dict(fit_forward=list(a),fit_reverse=list(b)),source_data=['numerical quadrature on a 60001-point grid']))
