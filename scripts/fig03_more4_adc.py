import numpy as np
from scipy.stats import norm
import figstyle as fs, matplotlib.pyplot as plt
def Dq(mu,b,A=4.,sd=1.):
    # uniform mid-rise quantiser with 2^b levels on [-A,A], outer cells extend to infinity
    K=2**b;e=np.concatenate([[-np.inf],np.linspace(-A,A,K+1)[1:-1],[np.inf]]);p=np.diff(norm.cdf(e));q=np.diff(norm.cdf(e,loc=mu));return (p*np.log(p/q)).sum(),(q*np.log(q/p)).sum()
for mu in (.2,.5,1,2):
    print('mu',mu,'unquantised D',mu**2/2,[ (b,round(Dq(mu,b)[0]/(mu**2/2),4)) for b in (1,2,3,4,6,8)])
print('2/pi',2/np.pi)
# range effect: 3-bit with different A
for A in (.5,1,2,3,4):print('A',A,'3bit mu=.5 ratio',Dq(.5,3,A)[0]/(.5**2/2),'4bit',Dq(.5,4,A)[0]/(.5**2/2))
bs=np.arange(1,9);fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
for mu,c,ls,mk in ((.2,'k','-','o'),(2,'r','--','s')):
    ax[0].plot(bs,[Dq(mu,b,A=4.)[0]/(mu**2/2) for b in bs],color=c,ls=ls,marker=mk,ms=4,label='$\\mu/\\sigma=%g$'%mu)
ax[0].axhline(2/np.pi,color='gray',lw=.8,ls=(0,(1,3)));ax[0].text(3.6,2/np.pi+.03,'$2/\\pi$',fontsize=8)
ax[0].set_xlabel('ADC bits $b$ (uniform steps over $\\pm4\\sigma$)');ax[0].set_ylabel('efficiency $D_q/D$');ax[0].set_ylim(0,1.05);ax[0].legend(fontsize=8,loc='lower right')
As=np.linspace(.3,5,60)
for b,c,ls in ((2,'k','-'),(3,'r','--'),(4,'b','-.')):ax[1].plot(As,[Dq(.5,b,A)[0]/.125 for A in As],color=c,ls=ls,label='$b=%d$ bits'%b)
ax[1].set_xlabel('full-scale range $A/\\sigma$ of the ADC');ax[1].set_ylabel('efficiency $D_q/D$ ($\\mu/\\sigma=0.5$)');ax[1].set_ylim(0,1.05);ax[1].legend(fontsize=8,loc='lower right')
fig.tight_layout();fs.save(fig,'ch03_more4_adc',params=dict(A=4))
