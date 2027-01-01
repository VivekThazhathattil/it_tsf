"""Extra figures for chapter 17: finite-length random binning, WZ auxiliary variable, naive subtraction vs WZ, plug-in estimation bias, vector WZ."""
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.special import gammaln, logsumexp
from scipy.stats import binom, norm
rng=np.random.default_rng(7)
# A: exact error of random binning + minimum-distance decoding, DSBS p
p=0.11; h=lambda q:-q*np.log2(q)-(1-q)*np.log2(1-q); print('h(p)',h(p))
def pe(n,R):
    w=np.arange(n+1); lc=gammaln(n+1)-gammaln(w+1)-gammaln(n-w+1)
    lV=np.logaddexp.accumulate(lc)           # log of ball volume incl. radius w
    V1=np.expm1(np.minimum(lV,700))-0.0      # V-1 other points in ball (x itself is at distance w)
    V1=np.where(lV>700,np.exp(np.minimum(lV,700)),V1)
    lnq=np.log1p(-2.0**(-n*R)) if n*R<1000 else -2.0**(-n*R)
    err=-np.expm1(V1*lnq) if True else 0
    return float(np.sum(binom.pmf(w,n,p)*err))
# Monte Carlo check at n=16
n=16; R=0.75; nb=int(2**(n*R)); trials=20000
X=rng.integers(0,2**n,trials); Z=(rng.random((trials,n))<p).astype(int); zi=(Z*(1<<np.arange(n))).sum(1)
pc=np.array([bin(i).count('1') for i in range(2**n)]); binof=rng.integers(0,nb,2**n); allx=np.arange(2**n); err=0
for k in range(trials):
    x=X[k]; y=x^zi[k]; cand=allx[binof==binof[x]]; d=pc[cand^y]; err+= np.sum(d<=pc[zi[k]])>1
print('MC n=16 R=.75',err/trials,'formula',pe(16,.75))
Rs=np.linspace(0.3,0.9,200); fig,ax=plt.subplots(figsize=(5.0,3.4))
for n,ls,c in [(16,LS[0],'k'),(50,LS[1],'r'),(200,LS[2],'b'),(1000,LS[3],'c')]:
    ax.semilogy(Rs,[max(pe(n,R),1e-12) for R in Rs],color=c,ls=ls,label='$n=%d$'%n)
ax.axvline(h(p),color='0.5',lw=.8); ax.text(h(p)+.005,1e-10,'$H(X|Y)=0.50$',fontsize=8)
ax.set_xlabel('bin rate $R$ (bit per source symbol)'); ax.set_ylabel('block error probability'); ax.set_ylim(1e-12,2); ax.legend(fontsize=7,loc='lower left')
fs.save(fig,'ch17_more_binfinite',params=dict(p=p))
for n in (50,200,1000):
    from scipy.optimize import brentq
    print('R for Pe=1e-3',n,brentq(lambda R:pe(n,R)-1e-3,0.3,1.2))
# B: WZ auxiliary variable
rho=0.9; c=1-rho**2; sv=np.logspace(-3,1.5,400); D=c*sv/(c+sv)
IXU=0.5*np.log2(1+1/sv); IUY=0.5*np.log2((1+sv)/(c+sv)); Rwz=IXU-IUY
assert np.allclose(Rwz,0.5*np.log2(c/D))
fig,ax=plt.subplots(figsize=(5.0,3.4))
ax.semilogx(D,IXU,'k-',label='$I(X;U)$: quantiser rate without binning'); ax.semilogx(D,IUY,'r--',label='$I(U;Y)$: saved by binning')
ax.semilogx(D,Rwz,'b-.',label='$R_{WZ}=I(X;U)-I(U;Y)$')
ax.set_xlim(0.19,0.005); ax.set_xlabel('distortion $D$ (mean-square error)'); ax.set_ylabel('rate (bit per sample)'); ax.legend(fontsize=7,loc='upper left'); ax.set_ylim(0,4.2)
fs.save(fig,'ch17_more_wzaux',params=dict(rho=rho))
Dt=0.05; s2=c*Dt/(c-Dt) ; print('B s2',s2,0.5*np.log2(1+1/s2),0.5*np.log2((1+s2)/(c+s2)),0.5*np.log2(c/Dt))
# C: naive subtraction/combining vs WZ
R=np.linspace(0,3,300); D0=2.0**(-2*R)
Dn=1/(1/c+1/D0-1); Dw=c*D0
fig,ax=plt.subplots(figsize=(5.0,3.4))
ax.plot(R,10*np.log10(D0),'k-',label='no side information'); ax.plot(R,10*np.log10(Dn),'r--',label='quantise $X$, then combine with $Y$')
ax.plot(R,10*np.log10(Dw),'b-.',label='Wyner--Ziv (optimal)'); ax.axhline(10*np.log10(c),color='0.5',lw=.8,ls=':'); ax.text(1.9,10*np.log10(c)+.6,'$D=1-\\rho^2$ (use $Y$ only)',fontsize=7)
ax.set_xlabel('rate $R$ (bit per sample)'); ax.set_ylabel('distortion $D$ (dB)'); ax.legend(fontsize=7,loc='lower left')
fs.save(fig,'ch17_more_naive',params=dict(rho=rho))
print('C R=1:',D0[100],Dn[100],Dw[100],'rate naive for Dw(1):',0.5*np.log2(1/(c*0.25)-1/c+1 ) if False else 0.5*np.log2(1+1/(c*0.25)-1/c))
# D: plug-in bias
r=0.8; dx=0.5; edges=np.arange(-4,4+dx,dx); K=len(edges)-1
sub=8; fine=np.linspace(-4,4,K*sub+1); fm=(fine[1:]+fine[:-1])/2; Xg,Yg=np.meshgrid(fm,fm,indexing='ij')
dens=np.exp(-(Xg**2-2*r*Xg*Yg+Yg**2)/(2*(1-r*r))); dens/=dens.sum()
P=dens.reshape(K,sub,K,sub).sum((1,3)); P/=P.sum(); Py=P.sum(0)
H=lambda q:-np.sum(q[q>0]*np.log2(q[q>0])); Ht=H(P)-H(Py); print('true H(X|Y) quantised',Ht,'cells',K*K)
Ns=[100,300,1000,3000,10000,100000]; pl=[];mm=[]
cdf=np.cumsum(P.ravel())
for N in Ns:
    a=[];b=[]
    for t in range(150):
        cnt=np.bincount(np.searchsorted(cdf,rng.random(N)),minlength=K*K).reshape(K,K); q=cnt/N; qy=q.sum(0)
        e=H(q)-H(qy); a.append(e); b.append(e+((cnt>0).sum()-(qy>0).sum())/(2*N*np.log(2)))
    pl.append(np.mean(a)); mm.append(np.mean(b)); print('N',N,np.mean(a),np.mean(b),np.std(a))
fig,ax=plt.subplots(figsize=(5.0,3.4))
ax.semilogx(Ns,pl,'ko-',ms=4,label='plug-in estimate'); ax.semilogx(Ns,mm,'rs--',ms=4,label='Miller--Madow corrected'); ax.axhline(Ht,color='b',ls=LS[2],label='true value')
ax.set_xlabel('number of samples $N$'); ax.set_ylabel('estimate of $H(X|Y)$ (bit)'); ax.legend(fontsize=7,loc='lower right')
fs.save(fig,'ch17_more_plugin',params=dict(rho=r,bin=dx,trials=150))
# E: vector WZ on POD-like modes
lam=np.arange(1,9)**(-5/3); s2=0.1; cc=lam*s2/(lam+s2)
def rwf(v,Dt):
    lo,hi=0,v.max()
    for _ in range(100):
        th=(lo+hi)/2
        if np.minimum(th,v).sum()>Dt: hi=th
        else: lo=th
    Di=np.minimum(th,v); return np.sum(0.5*np.log2(v/Di)),th,Di
print('lam',lam,'cc',cc)
for Dt in (0.05,0.2,0.3): print('E',Dt,rwf(lam,Dt)[0],rwf(cc,Dt)[0],rwf(lam,Dt)[1],rwf(cc,Dt)[1])
Dts=np.linspace(0.02,min(lam.sum(),cc.sum())*0.98,100)
fig,ax=plt.subplots(1,2,figsize=(6.8,3.2)); i=np.arange(1,9)
ax[0].semilogy(i,lam,'ko-',label='$\\lambda_i=\\mathrm{Var}\\,X_i$'); ax[0].semilogy(i,cc,'rs--',label='$c_i=\\mathrm{Var}(X_i|Y_i)$')
ax[0].set_xlabel('mode index $i$'); ax[0].set_ylabel('variance'); ax[0].legend(fontsize=7,loc='lower left'); ax[0].set_ylim(5e-3,2)
ax[1].plot(Dts,[rwf(lam,d)[0] for d in Dts],'k-',label='no side information'); ax[1].plot(Dts,[rwf(cc,d)[0] for d in Dts],'r--',label='decoder knows $Y$')
ax[1].set_xlabel('total distortion $D$'); ax[1].set_ylabel('total rate (bit per snapshot)'); ax[1].legend(fontsize=7,loc='upper right')
fig.tight_layout(); fs.save(fig,'ch17_more_vector',params=dict(sigma2=s2))
