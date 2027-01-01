from figstyle import *
from scipy.stats import gamma
from scipy.optimize import minimize_scalar
I=lambda a:a-1-np.log(a)
a=np.linspace(0.2,4,300); lamg=np.linspace(-5,0.999,4000)
leg=np.array([np.max(l*aa+np.log(1-l) for l in [lamg]) if False else np.max(lamg*aa+np.log(1-lamg)) for aa in a])  # lambda*a - Lambda, Lambda=-ln(1-lambda)
print('max |Legendre-closed|',np.max(np.abs(leg-I(a))))
ns=np.arange(2,401,2)
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].plot(a,I(a),'k',label=r'$I(a)=a-1-\ln a$'); ax[0].plot(a[::12],leg[::12],'ro',ms=3,label='numerical Legendre transform'); ax[0].plot(a,(a-1)**2/2,'b--',label=r'Gaussian: $(a-1)^2/2$')
ax[0].set_ylim(0,2.5); ax[0].set_xlabel(r'level $a$ of the sample mean'); ax[0].set_ylabel('rate function'); ax[0].legend(fontsize=7.5,loc='upper center')
for aa,c,ls in [(1.5,'k','-'),(2.5,'r','--')]:
    ex=-gamma.logsf(ns*aa,ns)/ns   # P(S_n>=n a), S_n~Gamma(n)
    ax[1].plot(ns,ex,color=c,ls=ls,label=rf'exact, $a={aa}$'); ax[1].axhline(I(aa),color=c,ls=':',lw=1)
    print(aa,'I',I(aa),'exact n=400',ex[-1],'n=50',ex[24])
ax[1].set_xlabel(r'number of summed variables $n$'); ax[1].set_ylabel(r'$-\frac{1}{n}\ln\Pr(\bar S_n\geq a)$'); ax[1].legend(fontsize=7.5)
fig.tight_layout(); save(fig,'ch02_more2_cramer')
