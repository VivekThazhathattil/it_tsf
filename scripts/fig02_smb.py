from figstyle import *
from matplotlib.ticker import FormatStrFormatter
rng=np.random.default_rng(2)
h=lambda p:-p*np.log2(p)-(1-p)*np.log2(1-p)
# (a) ergodic two-state Markov chain
p,q=0.1,0.3; P=np.array([[1-p,p],[q,1-q]]); Pi=np.array([q,p])/(p+q); H=Pi[0]*h(p)+Pi[1]*h(q)
N=4000
def path():
    x=np.empty(N,int); x[0]=rng.choice(2,p=Pi); u=rng.random(N)
    for i in range(1,N): x[i]=int(u[i]<P[x[i-1],1])
    return x
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
n=np.arange(1,N+1)
for j in range(6):
    x=path(); l=-np.log2(Pi[x[0]])-np.cumsum(np.r_[0,np.log2(P[x[:-1],x[1:]])])
    ax[0].plot(n,l/n,lw=0.8,color=['k','b','c','m','g','0.5'][j])
ax[0].axhline(H,color='r',lw=1.6); ax[0].set_xscale('log'); ax[0].set_ylim(0,1.0); ax[0].set_xlim(1,N)
ax[0].set_xlabel('$n$'); ax[0].set_ylabel(r'$-\frac{1}{n}\log_2 P(X_1^n)$ [bit/symbol]'); ax[0].text(1.5,H+0.03,r'$H=%.3f$'%H,color='r')
ax[0].yaxis.set_major_formatter(FormatStrFormatter('%.1f'))
# (b) non-ergodic mixture: Bern(0.1) or Bern(0.4) chosen once
pa,pb=0.1,0.4
for j in range(8):
    pc=[pa,pb][j%2]; x=(rng.random(N)<pc).astype(int); k=np.cumsum(x)
    lg=np.logaddexp(k*np.log(pa)+(n-k)*np.log(1-pa),k*np.log(pb)+(n-k)*np.log(1-pb))-np.log(2); ax[1].plot(n,-lg/np.log(2)/n,lw=0.8,color=['b','k'][j%2])
ax[1].axhline(h(pa),color='b',ls='--',lw=1); ax[1].axhline(h(pb),color='k',ls='--',lw=1)
ax[1].axhline(0.5*(h(pa)+h(pb)),color='r',lw=1.6); ax[1].set_xscale('log'); ax[1].set_xlim(1,N); ax[1].set_ylim(0,1.2)
ax[1].set_xlabel('$n$'); ax[1].set_ylabel(r'$-\frac{1}{n}\log_2 P(X_1^n)$ [bit/symbol]'); ax[1].yaxis.set_major_formatter(FormatStrFormatter('%.1f'))
ax[1].text(1.5,0.5*(h(pa)+h(pb))+0.03,r'$\lim H(X_1^n)/n$',color='r'); ax[1].text(1.5,h(pb)+0.03,r'$h_b(0.4)$'); ax[1].text(1.5,h(pa)+0.03,r'$h_b(0.1)$',color='b')
fig.tight_layout(); save(fig,'ch02_smb',params=dict(p=p,q=q,N=N,pa=pa,pb=pb,seed=2))
