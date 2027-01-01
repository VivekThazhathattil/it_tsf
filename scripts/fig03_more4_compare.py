import numpy as np
from scipy.stats import binom
from scipy.optimize import minimize_scalar
import figstyle as fs, matplotlib.pyplot as plt
p0,p1=.5,.6;ln=np.log
D=lambda a,b:a*ln(a/b)+(1-a)*ln((1-a)/(1-b))
D01=D(p0,p1);D10=D(p1,p0);print('D(P0||P1)',D01,D01/ln(2),'D(P1||P0)',D10,D10/ln(2))
r=minimize_scalar(lambda l:ln((1-p0)**(1-l)*(1-p1)**l+p0**(1-l)*p1**l),bounds=(0,1),method='bounded');C=-r.fun;print('Chernoff',C,'lam*',r.x)
# fixed-n Bayes error, equal priors, exact: decide H1 if k>=kstar (LR threshold: k*ln(p1/p0)+(n-k)ln(q1/q0) >=0)
def pe_bayes(n):
    k=np.arange(n+1);L=k*ln(p1/p0)+(n-k)*ln((1-p1)/(1-p0));d1=L>0;d1=d1|(L==0)
    a=binom.pmf(k,n,p0)[d1].sum();b=binom.pmf(k,n,p1)[~d1].sum();return .5*(a+b)
def n_bayes(t):
    n=1
    while pe_bayes(n)>t:n+=1
    return n
# Stein / NP with alpha fixed: smallest n with exact NP (nonrandomised, k>=c with P0(K>=c)<=alpha) and beta<=t
def n_np(alpha,t):
    n=1
    while True:
        k=np.arange(n+1);c=np.searchsorted(np.cumsum(binom.pmf(k,n,p0)[::-1])[::-1][::-1][::-1],0)
        sf=binom.sf(k-1,n,p0)  # P0(K>=k)
        ok=np.where(sf<=alpha)[0]
        if len(ok):
            c=ok[0];beta=binom.cdf(c-1,n,p1)
            if beta<=t:return n
        n+=1
# SPRT with alpha=beta=t: Wald approx and simulation
def sprt_n(t,sims=4000,seed=0):
    rng=np.random.default_rng(seed);A=ln((1-t)/t);out=[]
    for h,pp in ((0,p0),(1,p1)):
        ns=[]
        for _ in range(sims):
            s=0;n=0
            while abs(s)<A:
                x=rng.random()<pp;s+=ln(p1/p0) if x else ln((1-p1)/(1-p0));n+=1
            ns.append(n)
        out.append(np.mean(ns))
    return out
ts=[1e-1,1e-2,1e-3,1e-4]
nb=[n_bayes(t) for t in ts];nn=[n_np(.05,t) for t in ts];sp=[sprt_n(t,1500) for t in ts]
for t,a,b,c in zip(ts,nb,nn,sp):
    # Wald: E0[T]=[ (1-alpha) ln(beta/(1-alpha)) + alpha ln((1-beta)/alpha) ] / (-D01) with alpha=beta=t
    E0=((1-t)*ln(t/(1-t))+t*ln((1-t)/t))/(-D01);E1=((1-t)*ln((1-t)/t)+t*ln(t/(1-t)))/D10
    print('target',t,'Bayes n',a,'Chernoff est',round(ln(1/t)/C,1),'| NP(.05) n',b,'Stein est',round(ln(1/t)/D01,1),'| SPRT sim E0,E1',np.round(c,1),'Wald',round(E0,1),round(E1,1))
fig,ax=plt.subplots(figsize=(5.4,3.5))
lt=np.log10(ts)
ax.plot(-lt,nn,'r--s',ms=4,label='fixed $n$, false alarm $\\leq0.05$ (Stein)');ax.plot(-lt,nb,'k-o',ms=4,label='fixed $n$, both errors equal (Chernoff)');ax.plot(-lt,[x[0] for x in sp],'b-.^',ms=4,label='SPRT, mean sample size under $H_0$')
ax.set_xlabel('$-\\log_{10}$ of target error probability');ax.set_ylabel('samples needed $n$');ax.legend(fontsize=7.5,loc='upper left')
fig.tight_layout();fs.save(fig,'ch03_more4_compare',params=dict(p0=p0,p1=p1))
