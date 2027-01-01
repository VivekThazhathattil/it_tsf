import numpy as np, scipy.linalg as sl, matplotlib.pyplot as plt, figstyle as fs
t=np.linspace(0,6,601); B=np.array([[-1,100.],[0,-2]]); N=np.diag([-1,-2.])
n1=[np.linalg.norm(sl.expm(B*s),2) for s in t]; n0=[np.linalg.norm(sl.expm(N*s),2) for s in t]
fig,ax=plt.subplots(); ax.semilogy(t,n1,'k-',label=r'non-normal, $b=100$'); ax.semilogy(t,n0,'r--',label=r'normal, $b=0$')
ax.semilogy(t,np.exp(-t),'b:',label=r'$\mathrm{e}^{-t}$ (slowest eigenvalue)'); ax.set_xlabel('$t$'); ax.set_ylabel(r'$\|\mathrm{e}^{Bt}\|_2$'); ax.legend(); ax.set_ylim(1e-3,60)
fs.save(fig,'ch33_ml_nonnormal',params=dict(b=100))
