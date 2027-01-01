from figstyle import *
from matplotlib.ticker import FormatStrFormatter
rng=np.random.default_rng(5)
a,e=0.1,0.1   # hidden chain flip prob a, observation BSC(e)
T=np.array([[1-a,a],[a,1-a]]); Em=np.array([[1-e,e],[e,1-e]])
nmax=16
# exact joint prob of all 2^n sequences by forward recursion: alpha[y1..yn, state]
alpha=0.5*Em.T.copy()   # shape (y,state): P(y1,x1)
Hn=[]; 
def ent(al): 
    pr=al.sum(1); pr=pr[pr>0]; return -np.sum(pr*np.log2(pr))
Hn.append(ent(alpha))
for n in range(2,nmax+1):
    nxt=(alpha@T)            # (seq,state') 
    alpha=np.einsum('sx,yx->syx',nxt,Em).reshape(-1,2); Hn.append(ent(alpha))
Hn=np.array(Hn); n=np.arange(1,nmax+1)
Hc=np.diff(np.r_[0,Hn])
# Monte-Carlo entropy rate with forward filter
N=400000; x=np.empty(N,int); x[0]=0; u=rng.random(N)
for i in range(1,N): x[i]=x[i-1]^int(u[i]<a)
y=x^(rng.random(N)<e).astype(int); f=np.array([0.5,0.5]); L=0.
for i in range(N):
    g=(f@T if i else f)*Em[:,y[i]]; s=g.sum(); L-=np.log2(s); f=g/s
Hr=Hc[-1]; Hmc=L/N
fig,ax=plt.subplots(figsize=(5.2,3.2))
ax.plot(n,Hn/n,'r-o',ms=3.5,label=r'$H(Y_1^n)/n$'); ax.plot(n,Hc,'b--s',ms=3.5,label=r'$H(Y_n|Y_1^{n-1})$')
ax.axhline(Hr,color='k',ls=':',label=r'entropy rate $\approx%.3f$'%Hr)
ax.set_xlabel('$n$'); ax.set_ylabel('bit/symbol'); ax.set_xlim(1,nmax); ax.set_ylim(0.5,1.0); ax.yaxis.set_major_formatter(FormatStrFormatter('%.1f')); ax.legend()
save(fig,'ch02_hmm',params=dict(a=a,e=e,nmax=nmax,N=N)); print(Hr,Hmc,Hn/n,Hc)
