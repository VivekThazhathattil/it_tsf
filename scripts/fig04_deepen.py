from figstyle import *
from scipy.stats import norm, binom
hb=lambda x:-x*np.log2(x)-(1-x)*np.log2(1-x)
def D(p,q):
    p=np.array(p,float);q=np.array(q,float);m=p>0;return (p[m]*np.log2(p[m]/q[m])).sum()
# A: thresholded probe = BSC
sg=0.78;dl=norm.sf(1/sg)
fig,(a,b)=plt.subplots(1,2,figsize=(6.6,2.8));u=np.linspace(-3.5,3.5,400)
a.plot(u,norm.pdf(u,-1,sg),'b-',label=r'$u=-1$');a.plot(u,norm.pdf(u,1,sg),'r--',label=r'$u=+1$')
a.fill_between(u[u>0],norm.pdf(u[u>0],-1,sg),color='b',alpha=.25);a.fill_between(u[u<0],norm.pdf(u[u<0],1,sg),color='r',alpha=.25)
a.axvline(0,color='k',ls=':');a.set_xlabel(r'probe reading $\tilde u$ (arb. units)');a.set_ylabel('PDF of reading');a.set_ylim(0,0.75);a.legend(loc='upper center',fontsize=7,ncol=2)
a.text(1.6,0.3,r'shaded: $\delta=%.2f$'%dl,fontsize=8)
s=np.linspace(0.2,3,200);d=norm.sf(1/s);b.plot(s,1-hb(d),'k-');b.plot(sg,1-hb(dl),'ro')
b.set_xlabel(r'noise level $\sigma$');b.set_ylabel(r'capacity $C$ [bit/sample]');b.set_ylim(0,1)
fig.tight_layout();save(fig,'ch04_probe_bsc',params=dict(sigma=sg,delta=dl))
# B: concentration of the number of flips
fig,a=plt.subplots(figsize=(5.2,3.0));dl=0.1
for k,n in enumerate([20,100,1000]):
    j=np.arange(n+1);a.plot(j/n,binom.pmf(j,n,dl)*n,color='brc'[k],ls=LS[k],label=r'$n=%d$'%n)
a.axvline(dl,color='k',ls=':');a.set_xlim(0,0.4);a.set_xlabel(r'fraction of flipped bits $d_H/n$');a.set_ylabel(r'probability density of $d_H/n$ (arb.)');a.legend()
save(fig,'ch04_concentration',params=dict(delta=dl))
# C: cascade
k=np.arange(0,11);dk=(1-(1-2*.1)**k)/2;fig,a=plt.subplots(figsize=(5.2,3.0))
a.plot(k,1-hb(np.clip(dk,1e-12,.5-1e-12)),'ko-',ms=4);a.axhline(0,color='k',lw=.5)
a.set_xlabel(r'number $k$ of cascaded BSC(0.1) stages');a.set_ylabel(r'$\mathrm{I}(X;Y_k)$ for uniform $X$ [bit]');a.set_xlim(0,10)
save(fig,'ch04_cascade',params=dict(delta=.1))
# D: impostors
fig,a=plt.subplots(figsize=(5.2,3.0));n=np.arange(0,1001);I=1-hb(.1)
for j,R in enumerate([0.3,0.4,0.5,0.531,0.6,0.7]):
    a.plot(n,n*(R-I),color=C['krbcmg'[j]],ls=LS[j],label=r'$R=%.3g$'%R)
a.axhline(0,color='k',lw=.6);a.set_xlabel(r'blocklength $n$');a.set_ylabel(r'$\log_2$ of union bound $2^{n(R-I)}$');a.set_xlim(0,1000);a.legend(fontsize=8,ncol=2)
save(fig,'ch04_impostors',params=dict(I=I))
# E: converse
fig,a=plt.subplots(figsize=(5.2,3.0));R=np.linspace(0.3,1,300);Cc=1-hb(.1)
for j,n in enumerate([100,1000,10000]):
    a.plot(R,np.maximum(0,1-(Cc+1/n)/R),color='krb'[j],ls=LS[j],label=r'$n=%d$'%n)
a.axvline(Cc,color='g',ls=':');a.set_xlabel(r'rate $R$ [bits/use]');a.set_ylabel(r'lower bound on $P_e$');a.legend();a.set_xlim(.3,1);a.set_ylim(0,.55)
save(fig,'ch04_converse',params=dict(C=Cc))
# F: BEC ARQ
eps=0.2;fig,(a,b)=plt.subplots(1,2,figsize=(6.6,2.8));k=np.arange(1,9)
a.bar(k,(1-eps)*eps**(k-1),color='0.6',ec='k');a.axvline(1/(1-eps),color='r',ls='--');a.set_xlabel(r'uses $N$ per delivered bit');a.set_ylabel(r'probability $\Pr[N]$')
n=1000;j=np.arange(700,901);b.plot(j,binom.pmf(j,n,1-eps),'b-');b.axvline(n*(1-eps),color='r',ls='--');b.set_xlabel(r'unerased bits out of $n=1000$');b.set_ylabel('probability')
fig.tight_layout();save(fig,'ch04_bec_arq',params=dict(eps=eps))
# K: regime game
P0=[.9,.1];P1=[.2,.8];t=np.linspace(0.05,0.95,300);d0=[D(P0,[1-x,x]) for x in t];d1=[D(P1,[1-x,x]) for x in t]
fig,a=plt.subplots(figsize=(5.2,3.0));a.plot(t,d0,'b-',label=r'$D(P_0\|Q)$');a.plot(t,d1,'r--',label=r'$D(P_1\|Q)$');a.plot(t,np.maximum(d0,d1),'k:',lw=2,label=r'worst case $\max_x D(P_x\|Q)$')
i=np.argmin(np.maximum(d0,d1));a.plot(t[i],np.maximum(d0,d1)[i],'go');a.set_xlabel(r'model probability $Q(\mathrm{high})$');a.set_ylabel('redundancy [bit/sample]');a.set_ylim(0,2);a.legend(fontsize=8)
print(t[i],np.maximum(d0,d1)[i])
save(fig,'ch04_regime_game',params=dict(P0=P0,P1=P1))
