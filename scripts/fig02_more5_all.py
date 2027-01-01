import numpy as np, itertools
from math import log2, sqrt
import figstyle as fs, matplotlib.pyplot as plt
hb=lambda q:0 if q in(0,1) else -q*log2(q)-(1-q)*log2(1-q)
# ---- Q1 golden mean shift
phi=(1+sqrt(5))/2;q=np.linspace(0.001,0.999,500);h=np.array([hb(x)/(1+x) for x in q])
print('log2 phi',log2(phi),'argmax q',q[h.argmax()],1/phi**2,'max h',h.max())
print('SRW q=.5:',hb(.5)/1.5,'pi',2/3,1/3);pi=np.array([phi**2,1])/(phi**2+1);print('Parry pi',pi,'h',pi[0]*hb(1/phi**2))
for n in (10,20,30):
    cnt=sum(1 for _ in range(0))  # placeholder
F=[1,2]
for i in range(40):F.append(F[-1]+F[-2])   # F[k]=number of admissible strings of length k+1
for n in (10,20,40):print('n',n,'count',F[n-1],'log2/n',log2(F[n-1])/n)
# Parry chain: P(x^n) for strings with same endpoints
P=np.array([[1/phi,1/phi**2],[1,0]]);n=10;pr={}
for s in itertools.product([0,1],repeat=n):
    if any(s[i]==1 and s[i+1]==1 for i in range(n-1)):continue
    p=pi[s[0]]
    for a,b in zip(s[:-1],s[1:]):p*=P[a,b]
    pr[s]=p
print('n=10 admissible',len(pr),'sum prob',sum(pr.values()))
grp={}
for s,p in pr.items():grp.setdefault((s[0],s[-1]),[]).append(p)
for k,v in grp.items():print('endpoints',k,'count',len(v),'min/max prob',min(v),max(v))
fig,ax=plt.subplots(figsize=(5.2,3.3));ax.plot(q,h,'k-',label='$h(q)=h_b(q)/(1+q)$');ax.axhline(log2(phi),color='g',ls=':',label='$\\log_2\\varphi=0.694$')
ax.plot([0.5],[hb(.5)/1.5],'rs',label='fair choice $q=1/2$: $0.667$');ax.plot([1/phi**2],[log2(phi)],'bo',label='Parry chain $q=0.382$')
ax.set_xlabel('$q=P(0\\to1)$');ax.set_ylabel('entropy rate (bit per sample)');ax.legend(fontsize=8,loc='lower center');ax.set_ylim(0,0.8)
fig.tight_layout();fs.save(fig,'ch02_more5_parry',params={})
# ---- Q2 lagged MI
rng=np.random.default_rng(3);N=2_000_000;x=np.empty(N);x[0]=0.3141
for i in range(1,N):x[i]=4*x[i-1]*(1-x[i-1])
y=(2/np.pi)*np.arcsin(np.sqrt(x))
def mi(a,b,K):
    ia=np.minimum((a*K).astype(int),K-1);ib=np.minimum((b*K).astype(int),K-1);J=np.zeros((K,K));np.add.at(J,(ia,ib),1);J/=J.sum()
    pa=J.sum(1,keepdims=True);pb=J.sum(0,keepdims=True);m=J>0;return float((J[m]*np.log2(J[m]/(pa@pb)[m])).sum())
taus=np.arange(1,9);res={}
for K in (16,32,64):res[K]=[mi(y[:-t],y[t:],K) for t in taus];print('K',K,np.round(res[K],3),'expected',[max(0,log2(K)-t) for t in taus])
rho=[np.corrcoef(x[:-t],x[t:])[0,1] for t in taus];print('rho logistic',np.round(rho,4))
tt=np.linspace(0.05,4,200);rho_ou=np.exp(-tt);I_ou=-0.5*np.log2(1-rho_ou**2)
for t in (0.1,0.5,1,2,4):print('OU tau/T',t,'rho',np.exp(-t),'I',-0.5*log2(1-np.exp(-2*t)))
fig,axs=plt.subplots(1,2,figsize=(7.4,3.2))
axs[0].plot(tt,rho_ou,'k-',label='correlation $\\rho$');axs[0].semilogy(tt,I_ou,'r--',label='mutual information $I$ (bit)');axs[0].set_xlabel('$\\tau/T$');axs[0].set_ylabel('$\\rho$, $I$');axs[0].set_ylim(1e-4,10);axs[0].legend(fontsize=8)
for K,ls,c in zip((16,32,64),('o-','s--','^-.'),'kbr'):axs[1].plot(taus,res[K],c+ls,ms=4,mfc='none',label=f'$K={K}$ bins')
axs[1].plot(taus,rho,'g*:',label='correlation of $x_n$');axs[1].set_xlabel('lag $\\tau$ (iterations)');axs[1].set_ylabel('$I(y_n;y_{n+\\tau})$ (bit), $\\rho$');axs[1].legend(fontsize=8)
fig.tight_layout();fs.save(fig,'ch02_more5_lagmi',params=dict(N=N))
# ---- Q3 KL rate
a,b=0.05,0.10
D=lambda a,b:a*log2(a/b)+(1-a)*log2((1-a)/(1-b))
print('D(P||Q) rate',D(a,b),'D(Q||P)',D(b,a))
def sim(p,n,M):
    flips=rng.random((M,n-1))<p;return flips
def llr(flips):
    return np.where(flips,log2(a/b),log2((1-a)/(1-b))).sum(1)  # LLR log P/Q
out={}
for n in (50,200,800):
    fP=sim(a,n,4000);fQ=sim(b,n,4000);out[n]=(llr(fP)/(n-1),llr(fQ)/(n-1));print(n,'mean under P',out[n][0].mean(),'under Q',out[n][1].mean(),'std P',out[n][0].std())
n0=100;t=(1)
print('Stein: n for miss 1e-6 at fixed FA: ~',log2(1e6)/D(a,b))
fig,ax=plt.subplots(figsize=(5.2,3.3));bins=np.linspace(-0.2,0.25,60)
for n,c,ls in zip((50,200,800),'krb',('-','--','-.')):ax.hist(out[n][0],bins=bins,histtype='step',color=c,ls=ls,density=True,label=f'$n={n}$, data from $P$')
ax.axvline(D(a,b),color='g',ls=':',label='$\\bar D(P\\|Q)=%.4f$'%D(a,b));ax.set_xlabel('log-likelihood ratio per step (bit)');ax.set_ylabel('density');ax.legend(fontsize=8)
fig.tight_layout();fs.save(fig,'ch02_more5_markovD',params=dict(a=a,b=b))
