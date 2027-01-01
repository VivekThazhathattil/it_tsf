import numpy as np, figstyle as fs
from scipy.special import erfc
h=lambda p: np.where((p>0)&(p<1),-p*np.log2(np.clip(p,1e-12,1))-(1-p)*np.log2(np.clip(1-p,1e-12,1)),0)
fig,ax=fs.plt.subplots(figsize=(5.2,3.4))
for sig,c,ls in [(0.5,'r','-'),(1.0,'b','--'),(0.3,'k','-.')]:
    pe=0.5*erfc(1/(2*sig)/np.sqrt(2)); q=np.linspace(0.5,1,200)
    ax.plot(q*pe+(1-q)*0.5,h(q),color=c,ls=ls,label=r'$\sigma=%g$ ($p_e=%.3f$)'%(sig,pe))
ax.set_xlabel('sensing error probability'); ax.set_ylabel('communication rate $h(q)$ (bit/use)'); ax.legend()
fs.save(fig,'ch19_isac',params=dict(model='Y=S*X+Z, S in {0,1} equiprobable, X in {0,1}, P(X=1)=q; detect S by threshold when X=1, guess when X=0'))
for sig in [0.5]:
    pe=0.5*erfc(1/(2*sig)/np.sqrt(2)); print(pe, 0.5*pe+0.25, 1*pe)
