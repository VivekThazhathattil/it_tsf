from figstyle import *
from scipy.stats import binom
from scipy.special import gammaln
def hb(x): return -x*np.log2(x)-(1-x)*np.log2(1-x)
dl=0.1; C=1-hb(dl); Er=-1-0.5*np.log2(dl*(1-dl)); print('C',C,'E_r',Er,'wrong',1-hb(dl)-0.5*np.log2(dl*(1-dl)))
# --- repetition codes
ns=np.arange(1,102,2); Pe=binom.sf((ns-1)//2,ns,dl); Pe[0]=dl
fig,(a,b)=plt.subplots(1,2,figsize=(6.4,3.0))
a.semilogy(ns,Pe,'ro',ms=3,label='exact majority-vote'); a.semilogy(ns,2.0**(-ns*Er),'k--',label=r'Chernoff $2^{-nD(1/2\|\delta)}$')
a.set_xlabel(r'repetition length $n$'); a.set_ylabel(r'$P_e$'); a.set_xlim(0,100); a.set_ylim(1e-16,1); a.legend(fontsize=8,loc='upper right')
b.semilogy(1/ns,Pe,'ro-',ms=3,lw=0.8,label='repetition codes'); b.axvline(C,color='b',ls='-.',label=r'$C=1-h_b(\delta)$')
b.set_xlabel(r'rate $R=1/n$ [bits/use]'); b.set_ylabel(r'$P_e$'); b.set_xlim(0,1.0); b.set_ylim(1e-16,1); b.legend(fontsize=8,loc='lower left')
b.fill_betweenx([1e-16,1],0,C,color='b',alpha=0.08); b.text(0.12,3e-6,r'Shannon: any $R<C$' '\n' r'reachable with $P_e\to0$',fontsize=8,color='b')
fig.tight_layout(); save(fig,'ch04_repetition',params=dict(delta=dl,C=C,Er=Er))
# --- pentagon zero-error code (2 uses of 5-ary noisy typewriter)
fig,ax=plt.subplots(figsize=(3.6,3.6)); cols=['k','r','b','c','m']
for w in range(5):
    x,y=w,(2*w)%5
    for dx in (0,1):
        for dy in (0,1): ax.add_patch(plt.Rectangle(((x+dx)%5-.5+0.0,(y+dy)%5-.5+0.0),1,1,fc=cols[w],alpha=0.25,ec='none'))
    ax.plot(x,y,'o',color=cols[w],ms=7); ax.text(x+0.12,y+0.12,r'$w_%d$'%w,fontsize=8)
ax.set_xticks(range(5)); ax.set_yticks(range(5)); ax.set_xlim(-.5,4.5); ax.set_ylim(-.5,4.5); ax.set_aspect('equal'); ax.grid(True,lw=0.4)
ax.set_xlabel(r'first symbol: $x_1$ or output $y_1$'); ax.set_ylabel(r'second symbol: $x_2$ or output $y_2$')
save(fig,'ch04_pentagon',params={})
# verify disjointness
outs=[{((w+a)%5,(2*w+b)%5) for a in (0,1) for b in (0,1)} for w in range(5)]
print('disjoint',all(not(outs[i]&outs[j]) for i in range(5) for j in range(i)),'rate',np.log2(5)/2,'C',np.log2(5)-1)
# --- random coding ensemble error (ML decoding, exact for ensemble; ties counted as errors)
fig,ax=plt.subplots(figsize=(5.2,3.3)); Rg=np.linspace(0.02,0.95,60)
for k,n in enumerate([20,50,100,200,500]):
    d=np.arange(n+1); pd=binom.pmf(d,n,dl); cdf=binom.cdf(d,n,0.5)
    Pr=[(pd*(-np.expm1((np.round(2**(n*R))-1)*np.log1p(-np.minimum(cdf,1-1e-16))))).sum() for R in Rg]
    ax.semilogy(Rg,np.maximum(Pr,1e-6),color='kbrcm'[k],ls=LS[k%4],label=r'$n=%d$'%n)
ax.axvline(C,color='g',ls=':',lw=1.2); ax.text(C+0.01,2e-6,r'$C=%.3f$'%C,color='g',fontsize=9)
ax.set_xlim(0,1); ax.set_ylim(1e-6,1); ax.set_xlabel(r'rate $R$ [bits/use]'); ax.set_ylabel(r'ensemble $P_e$ (ML decoder)'); ax.legend(fontsize=8,loc='upper left')
save(fig,'ch04_random_code',params=dict(delta=dl,n=[20,50,100,200,500]))
