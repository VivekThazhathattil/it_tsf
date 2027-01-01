from figstyle import *
N=4096;k=np.arange(1,N+1);s2=k**(-5/3)
fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.loglog(k,s2,'k-',label=r'$\sigma_k^2=k^{-5/3}$')
for th,c,l in ((1e-4,'r','--'),(1e-5,'b','-.')):
    m=s2>th;R=0.5*np.log2(s2[m]/th).sum();D=th*m.sum()+s2[~m].sum()
    print(th,m.sum(),R,D/s2.sum(),D,s2.sum())
    ax.axhline(th,color=c,ls=l,label=rf'$\theta=10^{{{int(np.log10(th))}}}$: {m.sum()} modes, {R:.0f} bit')
    ax.fill_between(k,th,s2,where=m,color=c,alpha=.15)
ax.set_xlabel('mode number $k$');ax.set_ylabel(r'variance $\sigma_k^2$');ax.legend(loc='lower left',fontsize=8);ax.set_xlim(1,N);ax.set_ylim(1e-7,2)
save(fig,'ch07_revwf',params=dict(N=N))
