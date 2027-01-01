from figstyle import *
from scipy.stats import binom
rng=np.random.default_rng(13); p0,p1=0.5,0.6; al=be=1e-3
A=np.log((1-be)/al); B=np.log(be/(1-al)); l1=np.log(p1/p0); l0=np.log((1-p1)/(1-p0))
def run(p,R=20000,Nmax=20000):
    st=np.zeros(R,int); dec=np.zeros(R,int); S=np.zeros(R); act=np.ones(R,bool)
    for t in range(1,Nmax+1):
        x=rng.random(act.sum())<p; idx=np.where(act)[0]; S[idx]+=np.where(x,l1,l0)
        up=S[idx]>=A; dn=S[idx]<=B; fin=idx[up|dn]; st[fin]=t; dec[fin]=np.where(up[up|dn],1,0); act[fin]=False
        if not act.any(): break
    return st,dec
s0,d0=run(p0); s1,d1=run(p1)
D1=p1*np.log(p1/p0)+(1-p1)*np.log((1-p1)/(1-p0)); D0=p0*np.log(p0/p1)+(1-p0)*np.log((1-p0)/(1-p1))
print('H0: mean N',s0.mean(),'false alarm',d0.mean(),'Wald ASN',((1-al)*B+al*A)/(-D0)); print('H1: mean N',s1.mean(),'miss',1-d1.mean(),'Wald ASN',((1-be)*A+be*B)/D1)
# fixed-sample NP test with both errors <=1e-3 (threshold on count)
for n in range(300,3000):
    k=np.arange(n+1); L=k*l1+(n-k)*l0; best=None
    # choose threshold t (reject H0 if k>=t)
    t=int(binom.isf(al,n,p0))+1  # P0(k>=t)<=al
    if binom.cdf(t-1,n,p1)<=be: print('fixed n',n,'t',t,'alpha',binom.sf(t-1,n,p0),'beta',binom.cdf(t-1,n,p1)); nfix=n; break
fig,ax=plt.subplots(figsize=(4.8,3.1))
bins=np.arange(0,2400,60); ax.hist(s1,bins=bins,color='0.75',density=True,label='SPRT stopping time under $H_1$'); ax.axvline(s1.mean(),color='r',ls='--',label='mean $%d$'%round(s1.mean())); ax.axvline(nfix,color='b',ls='-.',label='fixed-sample test: $n=%d$'%nfix)
ax.set_xlabel('number of samples used'); ax.set_ylabel('probability density'); ax.legend(fontsize=8); fig.tight_layout(); save(fig,'ch03_more_sprt',params=dict(p0=p0,p1=p1,alpha=al,beta=be,runs=20000,seed=13))
print('max',s1.max(),np.percentile(s1,[50,90,99]))
