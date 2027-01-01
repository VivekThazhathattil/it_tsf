import numpy as np
from scipy.stats import binom
import figstyle as fs, matplotlib.pyplot as plt
p0,p1=.5,.6;ln=np.log;l1,l0=ln(p1/p0),ln((1-p1)/(1-p0))
def risk(n,pi1,rule_pi1=None):
    rp=pi1 if rule_pi1 is None else rule_pi1;k=np.arange(n+1);L=k*l1+(n-k)*l0;d1=L>=ln((1-rp)/rp)
    a=binom.pmf(k,n,p0)[d1].sum();b=binom.pmf(k,n,p1)[~d1].sum();return (1-pi1)*a+pi1*b,a,b
ns=np.arange(1,1501)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
for pi1,c,ls in ((.5,'k','-'),(.1,'r','--'),(.01,'b','-.')):
    ax[0].semilogy(ns,[risk(n,pi1)[0] for n in ns],color=c,ls=ls,label='$\\pi_1=%g$'%pi1)
ax[0].set_xlabel('number of samples $n$');ax[0].set_ylabel('Bayes error probability');ax[0].legend(fontsize=8,loc='lower left');ax[0].set_ylim(1e-8,.6)
# slope
for pi1 in (.5,.1,.01):print('pi1',pi1,'n=0 error',min(pi1,1-pi1),[ (n,risk(n,pi1)[0],-ln(risk(n,pi1)[0])/n) for n in (50,200,800)])
print('equal-prior rule with prior .01: n=100',risk(100,.01,.5)[0],'optimal',risk(100,.01)[0],'always-H0',.01)
print('n=300',risk(300,.01,.5)[0],risk(300,.01)[0]);print('n=20',risk(20,.01,.5)[0],risk(20,.01)[0],'a b optimal',risk(20,.01)[1:])
r=[risk(n,.01,.5)[0]/risk(n,.01)[0] for n in ns]
ax[1].plot(ns,r,'k-',lw=.8);ax[1].set_xlabel('number of samples $n$');ax[1].set_ylabel('error ratio, wrong / right prior');ax[1].set_xlim(0,1500)
print('ratio at 20,100,500,1500',[r[i-1] for i in (20,100,500,1500)],'max',max(r),'at',ns[int(np.argmax(r))])
fig.tight_layout();fs.save(fig,'ch03_more4_priors',params=dict(p0=p0,p1=p1))
