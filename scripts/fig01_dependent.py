from figstyle import *
import heapq, itertools
rng=np.random.default_rng(1); lg=np.log2
# ---- A: time averages, non-ergodic mixture vs ergodic Markov chain
N=4000; n=np.arange(1,N+1)
fig,ax=plt.subplots(1,2,figsize=(6.8,2.9),sharey=True)
for j in range(8):
    z=j%2; x=np.zeros(N) if z==0 else rng.integers(0,2,N)
    ax[0].semilogx(n,np.cumsum(x)/n,color='rbkmcg'[j%6],ls=LS[j%4],lw=1.0)
ax[0].axhline(0.25,color='k',lw=1.4,ls=LS[3]); ax[0].text(1.3,0.28,r'ensemble mean $1/4$',fontsize=8,bbox=dict(fc='w',ec='none',pad=1))
a,b=0.1,0.3; pi1=a/(a+b)
for j in range(8):
    x=np.zeros(N,int); x[0]=rng.random()<pi1
    u=rng.random(N)
    for i in range(1,N): x[i]=(u[i]<a) if x[i-1]==0 else (u[i]>=b)
    ax[1].semilogx(n,np.cumsum(x)/n,color='rbkmcg'[j%6],ls=LS[j%4],lw=1.0)
ax[1].axhline(pi1,color='k',lw=1.4,ls=LS[3]); ax[1].text(1.3,0.80,r'$\pi_1=1/4$ (dotted)',fontsize=8)
for A,t in zip(ax,('(a) non-ergodic mixture','(b) ergodic Markov chain')): A.set_xlabel(r'$n$'); A.text(0.97,0.95,t,transform=A.transAxes,ha='right',va='top',fontsize=9); A.set_ylim(-0.02,1.0); A.set_xlim(1,N)
ax[0].set_ylabel(r'$\frac{1}{n}\sum_{i=1}^{n}X_i$'); fig.tight_layout(); save(fig,'ch01_ergodic',params={'N':N,'seed':1,'markov':(a,b)})
# ---- B: -(1/n)log P  for Markov (AEP holds) and the mixture (AEP fails)
hb=lambda q:-(q*lg(q)+(1-q)*lg(1-q)); Hr=(1-pi1)*hb(a)+pi1*hb(b); Hm=hb(pi1)
N=3000; n=np.arange(1,N+1); fig,ax=plt.subplots(1,2,figsize=(6.8,2.9))
for j in range(6):
    x=np.zeros(N,int); x[0]=rng.random()<pi1; u=rng.random(N); ll=np.zeros(N); ll[0]=-lg(pi1 if x[0] else 1-pi1)
    for i in range(1,N):
        pt=(a if x[i-1]==0 else 1-b); x[i]=u[i]<pt if x[i-1]==0 else u[i]>=b
        pr=a if x[i-1]==0 else 1-b; ll[i]=-lg(pr if x[i] else 1-pr)
    ax[0].semilogx(n,np.cumsum(ll)/n,color='rbkmcg'[j],ls=LS[j%4],lw=1.0)
ax[0].axhline(Hr,color='k',lw=1.4,ls=LS[3]); ax[0].text(1000,Hr-0.03,rf'$\bar H={Hr:.3f}$',fontsize=8,va='top',ha='right')
ax[0].axhline(Hm,color='0.5',lw=0.8); ax[0].text(1.3,Hm+0.02,rf'$H(\pi)={Hm:.3f}$',fontsize=8,color='0.3'); ax[0].set_ylim(0,1.5)
ax[0].set_ylabel(r'$-\frac{1}{n}\log_2 P(x^n)$ [bits/symbol]')
nn=np.arange(1,400); ax[1].semilogx(nn,-lg(0.5+0.5*2.0**(-nn))/nn,'r',label=r'$Z=1$ (all zeros)'); ax[1].semilogx(nn,(1+1/nn)+0*nn-lg(1+2.0**(-nn)*0)/nn*0,'b',ls=LS[1],label=r'$Z=2$ (i.i.d. fair bits)')
ax[1].axhline(0.5,color='k',lw=1.4,ls=LS[3]); ax[1].text(1.3,0.53,r'$\bar H=1/2$',fontsize=8); ax[1].set_ylim(0,2.1); ax[1].legend(loc='center right',fontsize=8); ax[1].set_xlim(1,400)
for A,t in zip(ax,('(a) Markov chain: AEP holds','(b) mixture: AEP fails')): A.set_xlabel(r'$n$'); A.text(0.97,0.95,t,transform=A.transAxes,ha='right',va='top',fontsize=9)
ax[0].set_xlim(1,N); fig.tight_layout(); save(fig,'ch01_markov_aep',params={'a':a,'b':b,'Hrate':Hr})
print('Hrate',Hr,'H(pi)',Hm)
# ---- C: Huffman on blocks
def huff(pr):
    h=[(q,i,[i]) for i,q in enumerate(pr)]; heapq.heapify(h); ln=np.zeros(len(pr)); c=itertools.count(len(pr))
    while len(h)>1:
        q1,_,s1=heapq.heappop(h); q2,_,s2=heapq.heappop(h)
        for i in s1+s2: ln[i]+=1
        heapq.heappush(h,(q1+q2,next(c),s1+s2))
    return ln
p=0.1; H=hb(p); ms=range(1,13); Lm=[]
for m in ms:
    k=np.array([bin(i).count('1') for i in range(2**m)]); pr=p**k*(1-p)**(m-k); Lm.append((pr*huff(pr)).sum()/m)
mm=np.array(list(ms)); fig,ax=plt.subplots(figsize=(5.2,3.2))
ax.plot(mm,Lm,'ro-',ms=4,label=r'Huffman $\mathbb{E}L/m$'); ax.plot(mm,H+1/mm,'b',ls=LS[1],label=r'$H(X)+1/m$'); ax.axhline(H,color='k',label=r'$H(X)=0.469$'); ax.plot(mm,np.ones_like(mm),'g',ls=LS[2],label='uncoded (1 bit)')
ax.set_xlabel(r'source block length $m$'); ax.set_ylabel('bits per source symbol'); ax.set_ylim(0.4,1.1); ax.set_xlim(1,12); ax.legend(loc='center right',fontsize=8)
fig.tight_layout(); save(fig,'ch01_huffman_blocks',params={'p':p}); print(Lm[:4])
