"""nb7 ch32: HermiteE tools, PCE example, Karhunen-Loeve/Cameron-Martin, aleatory vs epistemic."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from numpy.polynomial import hermite_e as H
from math import factorial,sqrt,pi
rng=np.random.default_rng(3)
x2,w2=H.hermegauss(2);print('deg2',x2,w2,sqrt(2*pi)/2)
x5,w5=H.hermegauss(5);print('deg5 nodes',x5,'sum w',w5.sum(),sqrt(2*pi))
sig=1.0;ex=np.exp(sig**2/2)
for d in [2,3,5,10]:
    x,w=H.hermegauss(d);print('quad deg',d,'E e^xi',np.sum(w*np.exp(sig*x))/sqrt(2*pi),'err',np.sum(w*np.exp(sig*x))/sqrt(2*pi)-ex)
print('He2(1.5)',H.hermeval(1.5,[0,0,1]),1.5**2-1,'He3(2)',H.hermeval(2,[0,0,0,1]),8-6)
# PCE of exp(sigma xi) by coefficients vs terms
c=lambda K,s:[s**k*np.exp(s**2/2)/factorial(k) for k in range(K+1)]
xs=np.linspace(-3,3,400);fig,ax=plt.subplots(1,3,figsize=(9.6,3))
for n,st in zip(range(1,5),['k-','r--','b-.','m:']):ax[0].plot(xs,H.hermeval(xs,[0]*n+[1]),st,label=f'$He_{n}$')
ax[0].set_ylim(-8,8);ax[0].set_xlabel('$x$');ax[0].set_ylabel('$He_n(x)$');ax[0].legend(ncol=2,fontsize=7.5)
for K,st in zip([1,2,4,8],['k-','r--','b-.','m:']):ax[1].plot(xs,H.hermeval(xs,c(K,1)),st,label=f'$K={K}$')
ax[1].plot(xs,np.exp(xs),'g-',lw=0.6,label='exact');ax[1].set_ylim(0,22);ax[1].set_xlabel('$\\xi$');ax[1].set_ylabel('series for $\\mathrm{e}^{\\xi}$');ax[1].legend(fontsize=7.5)
Kk=np.arange(0,13);err=[];qerr=[]
for K in Kk:
    err.append(abs(H.hermeval(2,c(K,1))-np.exp(2)))
for d in range(1,13):
    x,w=H.hermegauss(d);qerr.append(abs(np.sum(w*np.exp(x))/sqrt(2*pi)-ex)+1e-17)
ax[2].semilogy(Kk,np.array(err)+1e-17,'ko-',ms=3,label='series error at $\\xi=2$');ax[2].semilogy(range(1,13),qerr,'rs--',ms=3,label='quadrature error of $\\mathbb{E}[\\mathrm{e}^\\xi]$')
ax[2].set_xlabel('degree $K$ / number of nodes');ax[2].set_ylabel('absolute error');ax[2].legend(fontsize=7.5);fig.tight_layout();fs.save(fig,'ch32_note_hermite')
print('series err K=4,8 at 2',err[4],err[8])
# PCE example: U=U0/(1+0.1 xi) and quadratic
U0=1.0;f=lambda s:U0/(1+0.1*s);P=6;xq,wq=H.hermegauss(40);wq=wq/sqrt(2*pi)
cf=[np.sum(wq*f(xq)*H.hermeval(xq,[0]*k+[1]))/factorial(k) for k in range(P+1)]
print('coeffs',np.round(cf,6),'mean',cf[0],'var',sum(factorial(k)*cf[k]**2 for k in range(1,P+1)))
xi=rng.standard_normal(10**6);ys=f(xi);print('MC mean var',ys.mean(),ys.var(),'surrogate var check');sur=H.hermeval(xi,cf);print('surrogate sample mean/var',sur.mean(),sur.var(),'max|sur-f| on samples with |xi|<4',np.max(abs(sur-ys)[abs(xi)<4]))
q=rng.standard_normal(10**6);ysq=q**2
fig,ax=plt.subplots(1,2,figsize=(7.4,3));bins=np.linspace(0.8,1.25,80)
ax[0].hist(ys,bins=bins,density=True,color='0.85',label='direct $U_0/(1+0.1\\xi)$');ax[0].hist(sur,bins=bins,density=True,histtype='step',color='r',ls='--',label='PCE surrogate, $K=6$')
ax[0].set_xlabel('$U/U_0$');ax[0].set_ylabel('PDF');ax[0].legend(fontsize=7.5)
ax[1].semilogy(range(P+1),np.abs(cf),'ko-',ms=3);ax[1].set_xlabel('order $k$');ax[1].set_ylabel('$|c_k|$');fig.tight_layout();fs.save(fig,'ch32_note_pce')
# Y = rho*xi1^2 + s xi1 xi2 
rho=0.8;s=np.sqrt(1-rho**2);z1=rng.standard_normal(10**6);z2=rng.standard_normal(10**6);a=z1;b=rho*z1+s*z2;print('E ab',np.mean(a*b),'var ab',np.var(a*b),'theory var',1+rho**2)
from math import comb
for d,p in [(2,3),(5,3),(10,3),(20,3),(20,5)]:print('terms d,p',d,p,comb(d+p,p))
# KL
k=np.arange(1,2001);lam=1/((k-0.5)**2*pi**2);print('sum lam',lam.sum(),'var',2*np.sum(lam**2),'1/3')
Ks=np.arange(1,11);fm=np.cumsum(lam)[:10]/0.5;fv=np.cumsum(lam**2)[:10]*2/(1/3);print(np.round(fm,4),np.round(fv,4))
fig,ax=plt.subplots(figsize=(5.2,3.3));ax.plot(Ks,fm,'ko-',ms=3,label='mean of $F$');ax.plot(Ks,fv,'rs--',ms=3,label='variance of $F$');ax.set_xlabel('number $K$ of Gaussian variables kept');ax.set_ylabel('fraction captured');ax.legend(loc='lower right');fs.save(fig,'ch32_note_cm')
# F=int W^2 simulation
n=1000;dW=rng.standard_normal((20000,n))/np.sqrt(n);W=np.cumsum(dW,1);F=np.mean(W**2,1);print('sim mean var of int W^2',F.mean(),F.var(),'int W var',np.mean(W,1).var(),'W1^2 var',(W[:,-1]**2).var())
# aleatory/epistemic
tau2=4.;s2=1.;ns=np.arange(0,31);post=1/(1/tau2+ns/s2);print('post var n=0,10,30',post[[0,10,30]],'total',s2+post[[0,10,30]])
fig,ax=plt.subplots(figsize=(5.2,3.3));ax.fill_between(ns,0,s2+0*ns,color='0.8',label='aleatory $\\sigma^2=1$');ax.fill_between(ns,s2,s2+post,color='r',alpha=0.3,label='epistemic (posterior var.)')
ax.plot(ns,s2+post,'k-');ax.set_xlabel('number $n$ of measurements');ax.set_ylabel('predictive variance');ax.legend();fs.save(fig,'ch32_note_uq')
