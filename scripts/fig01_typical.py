from figstyle import *
from scipy.stats import binom, norm
from scipy.special import gammaln, logsumexp
L2=np.log(2); p=0.1; H=-(p*np.log2(p)+(1-p)*np.log2(1-p)); V=p*(1-p)*np.log2((1-p)/p)**2
lc2=lambda n,k:(gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1))/L2          # log2 C(n,k)
lps=lambda n,k:(k*np.log2(p)+(n-k)*np.log2(1-p))                        # log2 prob of one sequence with k ones
# --- Fig A: concentration of -(1/n) log P(X^n)
fig,ax=plt.subplots(figsize=(5.4,3.2))
for n,ls_,c in zip((10,40,160,640),LS[:4],'kbrc'):
    k=np.arange(n+1); s=-lps(n,k)/n; ds=np.log2((1-p)/p)/n
    ax.plot(s[::-1],(binom.pmf(k,n,p)/ds)[::-1],color=c,ls=ls_,label=rf'$n={n}$')
ax.axvline(H,color='0.4',lw=0.8,ls=':'); ax.annotate(r'$H(X)=0.469$',xy=(H,7),xytext=(0.75,7),fontsize=9,arrowprops=dict(arrowstyle='->',lw=0.7),va='center')
ax.set_xlim(0,1.2); ax.set_ylim(0,None); ax.set_xlabel(r'$-\frac{1}{n}\log_2 P_{X^n}(X^n)$ [bits/symbol]'); ax.set_ylabel('probability density'); ax.legend(loc='upper right')
fig.tight_layout(); save(fig,'ch01_aep_conc',params={'p':p,'n':[10,40,160,640]})
# --- Fig B: probability and size of typical set
ns=np.unique(np.logspace(1,np.log10(4000),60).astype(int)); fig,ax=plt.subplots(1,2,figsize=(6.8,3.0))
for d,ls_,c in zip((0.1,0.05),LS[:2],'rb'):
    P=[];S=[]
    for n in ns:
        k=np.arange(n+1); m=np.abs(-lps(n,k)/n-H)<=d
        P.append(binom.pmf(k[m],n,p).sum()); S.append(logsumexp(lc2(n,k[m])*L2)/L2/n if m.any() else np.nan)
    ax[0].semilogx(ns,P,color=c,ls=ls_,label=rf'$\delta={d}$'); ax[1].semilogx(ns,S,color=c,ls=ls_,label=rf'$\delta={d}$')
    ax[1].axhline(H+d,color=c,lw=0.6,ls=':'); ax[1].axhline(H-d,color=c,lw=0.6,ls=':')
ax[1].axhline(H,color='k',lw=0.8); ax[1].axhline(1,color='0.5',lw=0.8); ax[1].text(12,0.96,r'$\log_2|\mathcal{A}|=1$',fontsize=8,va='top')
ax[1].text(12,H+0.01,r'$H(X)$',fontsize=8,va='bottom')
ax[0].set_xlabel(r'$n$'); ax[0].set_ylabel(r'$P(X^n\in A_\delta^{(n)})$'); ax[0].set_ylim(0,1.02); ax[0].legend(loc='lower right')
ax[1].set_xlabel(r'$n$'); ax[1].set_ylabel(r'$\frac{1}{n}\log_2|A_\delta^{(n)}|$'); ax[1].set_ylim(0,1.05); ax[1].legend(loc='center right')
fig.tight_layout(); save(fig,'ch01_typset',params={'p':p})
# --- Fig C: exact r(n,eps)/n
def rn(n,eps):
    k=np.arange(n+1); lpc=binom.logpmf(k,n,p)/L2; lc=lc2(n,k); ps=lps(n,k); cum=0; lcnt=-np.inf
    for kk in range(n+1):
        pc=2.0**lpc[kk]
        if cum+pc>=1-eps:
            lm=max(np.log2(1-eps-cum)-ps[kk],0); return np.ceil(logsumexp([lcnt*L2,lm*L2])/L2)
        cum+=pc; lcnt=logsumexp([lcnt*L2,lc[kk]*L2])/L2
ns=np.unique(np.logspace(1,np.log10(3000),40).astype(int)); fig,ax=plt.subplots(figsize=(5.4,3.3))
for eps,ls_,c in zip((0.1,0.01,0.5),LS[:3],'rbk'):
    r=np.array([rn(n,eps) for n in ns]); ax.semilogx(ns,r/ns,color=c,ls=ls_,label=rf'exact, $\epsilon={eps}$')
    ax.semilogx(ns,H+np.sqrt(V/ns)*norm.isf(eps)-0.5*np.log2(ns)/ns,color=c,ls=':',lw=0.9)
ax.axhline(H,color='0.4',lw=0.8); ax.text(12,H-0.012,r'$H(X)=0.469$',fontsize=8,va='top'); ax.set_ylim(0.3,1.05)
ax.set_xlabel(r'block length $n$'); ax.set_ylabel(r'$r(n,\epsilon)/n$ [bits/symbol]'); ax.legend(loc='upper right',fontsize=8)
fig.tight_layout(); save(fig,'ch01_rn',params={'p':p,'eps':[0.1,0.01,0.5],'dotted':'H+sqrt(V/n)Qinv(eps)-0.5log2(n)/n'})
# --- Fig D: Stein exponent  (exact Neyman-Pearson, randomised boundary)
P0,Q0=0.3,0.6; D=P0*np.log2(P0/Q0)+(1-P0)*np.log2((1-P0)/(1-Q0))
def wn(n,eps):
    k=np.arange(n+1); lp=lambda a:(k*np.log2(a)+(n-k)*np.log2(1-a)); lP=lp(P0); lQ=lp(Q0)   # accept H0 for small k (LR decreasing in k)
    pk=binom.pmf(k,n,P0); cum=np.cumsum(pk); kk=np.searchsorted(cum,1-eps); prev=cum[kk-1] if kk>0 else 0
    frac=(1-eps-prev)/pk[kk]; lq=np.log2(binom.pmf(k,n,Q0)+1e-300)
    return logsumexp(np.append(lq[:kk]*L2,lq[kk]*L2+np.log(frac)))/L2
ns=np.unique(np.logspace(1,np.log10(3000),40).astype(int)); fig,ax=plt.subplots(figsize=(5.4,3.3))
for eps,ls_,c in zip((0.1,0.001),LS[:2],'rb'): ax.semilogx(ns,[-wn(n,eps)/n for n in ns],color=c,ls=ls_,label=r'$-\frac{1}{n}\log_2 w(n,\epsilon)$, $\epsilon=$'+str(eps))
ax.axhline(D,color='k',lw=0.8); ax.text(12,D+0.006,rf'$D(P\|Q)={D:.3f}$ bits',fontsize=9); ax.set_ylim(0,0.4)
ax.set_xlabel(r'$n$'); ax.set_ylabel('error exponent [bits/sample]'); ax.legend(loc='lower right',fontsize=8)
fig.tight_layout(); save(fig,'ch01_stein',params={'P':P0,'Q':Q0,'D':D})
print(H,V,D)
