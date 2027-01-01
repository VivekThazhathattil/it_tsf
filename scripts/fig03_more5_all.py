import numpy as np
from math import log2
from scipy.stats import norm
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
import figstyle as fs, matplotlib.pyplot as plt
hb=lambda q:0 if q<=0 or q>=1 else -q*log2(q)-(1-q)*log2(1-q)
# ---- Q1 M-ary
M=4
def MI(d):
    mu=d*np.arange(M);py=lambda y:sum(norm.pdf(y-m) for m in mu)/M
    f=lambda y:-py(y)*np.log2(py(y)) if py(y)>0 else 0
    hY=quad(f,-8,mu[-1]+8,limit=200)[0];return hY-0.5*np.log2(2*np.pi*np.e)
def pe(d):return 2*(M-1)/M*norm.sf(d/2)
def fano(I):
    t=np.log2(M)-I;g=lambda P:hb(P)+P*log2(M-1)-t
    return 0.0 if t<=0 else brentq(g,0,(M-1)/M)
ds=np.linspace(0.3,6,60);P=[pe(d) for d in ds];Ii=[MI(d) for d in ds];F=[fano(i) for i in Ii]
for d in (1,2,3,4):print('d',d,'Pe',pe(d),'I',MI(d),'Fano LB',fano(MI(d)))
fig,axs=plt.subplots(1,2,figsize=(7.4,3.2))
axs[0].plot(ds,P,'k-',label='Bayes error (exact)');axs[0].plot(ds,F,'r--',label='Fano lower bound');axs[0].set_yscale('log');axs[0].set_xlabel('separation $d$ (in noise standard deviations)');axs[0].set_ylabel('error probability');axs[0].legend(fontsize=8)
axs[1].plot(ds,Ii,'b-');axs[1].axhline(2,color='g',ls=':');axs[1].set_xlabel('separation $d$');axs[1].set_ylabel('$I(X;Y)$ (bit)')
fig.tight_layout();fs.save(fig,'ch03_more5_fano',params=dict(M=M))
# ---- Q2 Le Cam
f=lambda c:c**2*norm.sf(c/2)/4
r=minimize_scalar(lambda c:-f(c),bounds=(0.5,6),method='bounded');print('best c',r.x,'const',f(r.x),'TV',1-2*norm.sf(r.x/2))
print('Pinsker version c=1: const',(1-0.5*1)/8,'; exact TV at c=1',f(1))
sig,n=0.5,100;print('sigma/sqrt n',sig/np.sqrt(n),'RMSE lower bound',sig/np.sqrt(n)*np.sqrt(f(r.x)))
cs=np.linspace(0.05,6,200);fig,ax=plt.subplots(figsize=(5.2,3.3));ax.plot(cs,[f(c) for c in cs],'k-',label='two-point bound (exact TV)')
ax.plot(cs[cs<=2],[(c**2/8)*(1-c/2) for c in cs[cs<=2]],'r--',label='via Pinsker')
ax.axhline(1,color='b',ls=':',label='sample mean: $1$');ax.set_xlabel('$c=\\delta\\sqrt{n}/\\sigma$');ax.set_ylabel('lower bound on $n\\,\\mathrm{MSE}/\\sigma^2$');ax.set_yscale('log');ax.legend(fontsize=8,loc='lower right')
fig.tight_layout();fs.save(fig,'ch03_more5_lecam',params={})
# Monte Carlo check: any estimator, e.g. sample mean & median & shrinkage: max risk over {0,delta}
rng=np.random.default_rng(2);c=r.x;nn=25;dl=c*sig/np.sqrt(nn)
for nm,est in (('mean',lambda x:x.mean(1)),('median',lambda x:np.median(x,1)),('0.5*mean',lambda x:0.5*x.mean(1)),('mean shrunk to mid',lambda x:np.full(x.shape[0],dl/2))):
    R=[np.mean((est(rng.normal(t,sig,(20000,nn)))-t)**2) for t in (0,dl)];print(nm,'max risk * n/sigma^2',max(R)*nn/sig**2)
# ---- Q3 power
s=np.linspace(-4,4,400);z1=norm.isf(0.05);z2=norm.isf(0.025)
p1=norm.sf(z1-s);p2=norm.sf(z2-s)+norm.sf(z2+s)
for v in (-2,0,1,2,3):print('s',v,'one-sided',norm.sf(z1-v),'two-sided',norm.sf(z2-v)+norm.sf(z2+v))
fig,ax=plt.subplots(figsize=(5.2,3.3));ax.plot(s,p1,'k-',label='one-sided test (reject if $\\bar x>1.645\\sigma/\\sqrt{n}$)');ax.plot(s,p2,'r--',label='two-sided test ($|\\bar x|>1.960\\sigma/\\sqrt{n}$)')
ax.axhline(0.05,color='g',ls=':',label='level $0.05$');ax.set_xlabel('$s=\\sqrt{n}\\,\\mu/\\sigma$');ax.set_ylabel('power $P(\\mathrm{reject})$');ax.legend(fontsize=7.5,loc='lower center',bbox_to_anchor=(0.5,1.0))
fig.tight_layout();fs.save(fig,'ch03_more5_ump',params={})
