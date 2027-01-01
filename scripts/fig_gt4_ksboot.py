"""KS distance with known vs fitted exponent, power law alpha=2.5, n=200."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
rng=np.random.default_rng(11); a=2.5; n=200
def D(x,al):
    x=np.sort(x); F=1-x**(1-al); return max(np.max(np.arange(1,n+1)/n-F),np.max(F-np.arange(n)/n))
Ds=[];Df=[]
for _ in range(5000):
    x=(1-rng.random(n))**(-1/(a-1)); Ds.append(D(x,a)); Df.append(D(x,1+n/np.log(x).sum()))
fig,ax=plt.subplots(figsize=(5.2,3.2)); b=np.linspace(0,0.16,45)
ax.hist(Ds,b,histtype='step',color='r',ls='--',density=True,label=r'true $\alpha$ used'); ax.hist(Df,b,histtype='step',color='b',density=True,label=r'$\alpha$ fitted to the same data')
ax.axvline(1.358/np.sqrt(n),color='k',ls=':'); ax.text(0.098,ax.get_ylim()[1]*0.75,'table value\n(5%)',fontsize=8)
ax.set_xlabel('KS distance $D$'); ax.set_ylabel('probability density'); ax.legend(loc='upper left',fontsize=8)
fs.save(fig,'ch36_gt_ksboot',params=dict(n=n,alpha=a,trials=5000))
