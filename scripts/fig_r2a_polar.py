"""ch04 jq: channel polarisation of the BEC(0.5)."""
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
def polar(eps,n):
    z=np.array([eps])
    for _ in range(n):z=np.stack([2*z-z*z,z*z],1).ravel()
    return z
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
for n,ls,c in zip([3,6,10,14],fs.LS,'krbc'):
    z=polar(0.5,n);cap=np.sort(1-z)
    ax[0].plot((np.arange(len(cap))+0.5)/len(cap),cap,ls=ls,color=c,label=r'$N=2^{%d}$'%n)
ax[0].set_xlabel('fraction of channels (sorted)');ax[0].set_ylabel('capacity $1-z$');ax[0].legend(loc='upper left')
Ns=2**np.arange(3,17);mid=[];
for n in range(3,17):
    z=polar(0.5,n);mid.append(((z>1e-3)&(z<1-1e-3)).mean())
ax[1].semilogx(Ns,mid,'ko-',ms=3);ax[1].set_xlabel('block length $N$');ax[1].set_ylabel('unpolarised fraction')
fig.tight_layout();print(fs.save(fig,'ch04_jq_polar',params=dict(eps=0.5,n=list(range(3,17))),source_data=['analytic BEC polarisation recursion']))
