from figstyle import *
from scipy.stats import binom
n=50; p0,p1=0.3,0.6; k=np.arange(n+1)
ell=(k*np.log2(p0/p1)+(n-k)*np.log2((1-p0)/(1-p1)))/n
D=p0*np.log2(p0/p1)+(1-p0)*np.log2((1-p0)/(1-p1)); D1=p1*np.log2(p1/p0)+(1-p1)*np.log2((1-p1)/(1-p0))
f0=binom.pmf(k,n,p0); f1=binom.pmf(k,n,p1); g=0.12
acc=ell>=g; alpha=f0[~acc].sum(); beta=f1[acc].sum()
fig,ax=plt.subplots(figsize=(5.6,3.6))
ax.semilogy(ell,f0,'r-o',ms=3,label='under $H_0$: Bern(0.3)'); ax.semilogy(ell,f1,'b--s',ms=3,label='under $H_1$: Bern(0.6)')
ax.axvline(g,color='k',ls=':',label='threshold $\\gamma=0.12$'); ax.axvline(D,color='g',ls='-.',lw=1,label='$+D(P_0\\|P_1)=0.265$'); ax.axvline(-D1,color='m',ls='-.',lw=1,label='$-D(P_1\\|P_0)=-0.277$')
ax.set_ylim(1e-12,1); ax.set_xlabel('$\\ell_n=\\frac{1}{n}\\log_2\\frac{P_0^n(x^n)}{P_1^n(x^n)}$ [bit/sample]'); ax.set_ylabel('probability'); ax.legend(loc='upper center',bbox_to_anchor=(0.5,-0.2),ncol=2,fontsize=8)

save(fig,'ch02_stein_llr',params=dict(n=n,gamma=g)); print(D,D1,alpha,beta)
