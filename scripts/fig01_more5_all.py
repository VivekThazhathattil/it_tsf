import heapq, zlib, lzma, numpy as np, itertools
import figstyle as fs, matplotlib.pyplot as plt
from math import isqrt, log2
H=lambda p:-sum(x*log2(x) for x in p if x>0)
# ---- Q1 Tunstall vs Huffman blocks, Bernoulli p1=0.1
p1=0.1;p0=0.9;Hs=H([p0,p1])
def tunstall(k):
    leaves=[(-p0,'0'),(-p1,'1')];heapq.heapify(leaves)
    while len(leaves)+1<=2**k:
        q,w=heapq.heappop(leaves);q=-q
        heapq.heappush(leaves,(-q*p0,w+'0'));heapq.heappush(leaves,(-q*p1,w+'1'))
    El=sum(-q*len(w) for q,w in leaves);return len(leaves),El,k/El,leaves
def huff_rate(n):
    probs=[p0**(n-bin(i).count('1'))*p1**bin(i).count('1') for i in range(2**n)]
    cnt=itertools.count();h=[(p,next(cnt),0.0) for p in probs] # (prob, id, unused)
    # mean length = sum of internal node probabilities
    pq=[(p,i) for i,p in enumerate(probs)];heapq.heapify(pq);L=0.0;c=len(probs)
    while len(pq)>1:
        a=heapq.heappop(pq);b=heapq.heappop(pq);s=a[0]+b[0];L+=s;heapq.heappush(pq,(s,c));c+=1
    return L/n
ks=np.arange(1,15);T=[];Hf=[];Ub=[]
for k in ks:
    M,El,r,_=tunstall(k);T.append(r);assert M==2**k
    Ub.append(Hs*(1+log2(1/p1)/(k-log2(1/p1))) if k>log2(1/p1) else np.nan)
    Hf.append(huff_rate(k) if k<=12 else np.nan)
print('H=',Hs);print('k Tunstall  HuffBlock  bound');
for k,t,h,u in zip(ks,T,Hf,Ub):print(k,round(t,4),round(h,4),round(u,4) if u==u else '-')
_,El,r,lv=tunstall(3);print('k=3 leaves',sorted([(w,round(-q,4)) for q,w in lv],key=lambda x:-x[1]),'El',El,'rate',r)
fig,ax=plt.subplots(figsize=(5.2,3.4))
ax.plot(ks,T,'ko-',ms=4,label='Tunstall (variable-to-fixed)');ax.plot(ks,Hf,'rs--',ms=4,mfc='none',label='Huffman on blocks of $k$ symbols')
ax.plot(ks,Ub,'b-.',label='bound $H\\,[1+\\frac{\\log_2(1/p_{\\min})}{k-\\log_2(1/p_{\\min})}]$');ax.axhline(Hs,color='g',ls=':',label='entropy $H=0.469$')
ax.set_ylim(0.4,1.1);ax.set_xlabel('$k$ ($2^k$ dictionary words or block length $k$)');ax.set_ylabel('code bits per source symbol');ax.legend(fontsize=8)
fig.tight_layout();fs.save(fig,'ch01_more5_tunstall',params=dict(p1=p1))
# ---- Q2 incompressibility: zlib / lzma on structured vs random bits
rng=np.random.default_rng(5);n=400000
def pack(b):return np.packbits(b.astype(np.uint8)).tobytes()
sq=bin(isqrt(2<<(2*n)))[2:][:n];sqrt2=np.array([int(c) for c in sq])
x=12345;lcg=np.empty(n,dtype=np.uint8)
for i in range(n):x=(1103515245*x+12345)%2**31;lcg[i]=(x>>30)&1
seqs={'fair coin':rng.integers(0,2,n),'Bernoulli(0.1)':(rng.random(n)<0.1).astype(int),'bits of sqrt(2)':sqrt2,'LCG bits (5-line program)':lcg,'period-7 pattern':np.tile([1,0,0,1,1,0,1],n//7+1)[:n]}
rows=[]
for nm,b in seqs.items():
    d=pack(b);z=len(zlib.compress(d,9))*8/n;l=len(lzma.compress(d,preset=9))*8/n;rows.append((nm,z,l));print(f'{nm:28s} zlib {z:.4f} lzma {l:.4f} bit/bit')
print('entropy Bernoulli(0.1)',Hs)
# counting: fraction of n-bit strings compressible by >=c bits
for c in (1,8,20):print('c',c,'fraction <=',2.0**(1-c))
fig,ax=plt.subplots(figsize=(5.2,3.2));nm=[r[0] for r in rows];xx=np.arange(len(nm))
ax.bar(xx-0.2,[r[1] for r in rows],0.4,color='w',edgecolor='k',hatch='//',label='zlib level 9');ax.bar(xx+0.2,[r[2] for r in rows],0.4,color='w',edgecolor='r',hatch='\\\\',label='lzma preset 9')
ax.axhline(Hs,color='b',ls='--',lw=1,label='$H=0.469$ of Bernoulli(0.1)')
ax.set_xticks(xx);ax.set_xticklabels(['fair\ncoin','Bern.\n(0.1)','$\\sqrt{2}$\nbits','LCG\nbits','period\n7'],fontsize=8);ax.set_ylabel('compressed bits per original bit');ax.set_ylim(0,1.45);ax.legend(fontsize=8,loc='upper center',ncol=1)
fig.tight_layout();fs.save(fig,'ch01_more5_kolmo',params=dict(n=n))
# ---- Q3 guesswork
def guess(p):
    q=np.sort(p)[::-1];return float(np.sum(q*np.arange(1,len(q)+1)))
def Hq(p):p=p[p>0];return float(-(p*np.log2(p)).sum())
M=1024;A=np.r_[0.5,np.full(M-1,0.5/(M-1))];HA=Hq(A);K=2**HA
print('A: H',HA,'2^H',K,'EG',guess(A),'(sum sqrt p)^2',np.sqrt(A).sum()**2,'H_half',2*np.log2(np.sqrt(A).sum()))
Ku=int(round(K));B=np.full(Ku,1/Ku);print('B uniform K=',Ku,'H',Hq(B),'EG',guess(B))
rng=np.random.default_rng(1);pts=[]
for _ in range(3000):
    m=int(rng.integers(8,200));a=10**rng.uniform(-2,1.5);p=rng.dirichlet(np.full(m,a))
    if (p>0).sum()<2:continue
    s=np.sqrt(p).sum()**2;g=guess(p);h=Hq(p);pts.append((h,2*np.log2(np.sqrt(p).sum()),np.log2(g),np.log(m)))
    assert g<=s*(1+1e-9);assert g>=s/(1+np.log(m))*(1-1e-9)
    if h>=2:assert g>=2**(h-2)+1-1e-9
pts=np.array(pts);print('all 3000 pmfs satisfy: EG<=(sum sqrt p)^2, EG>=(sum sqrt p)^2/(1+ln M), Massey')
# iid blocks: growth exponent of E[G] for Bernoulli(0.1) blocks
for n_ in (4,8,12,16):
    pb=np.array([p0**(n_-bin(i).count('1'))*p1**bin(i).count('1') for i in range(2**n_)]);print('n',n_,'log2EG/n',log2(guess(pb))/n_)
print('H',Hs,'H_half',2*log2(np.sqrt(p0)+np.sqrt(p1)))
fig,axs=plt.subplots(1,2,figsize=(7.4,3.2),sharey=True)
axs[0].plot(pts[:,0],pts[:,2],'k.',ms=2);hh=np.linspace(2,8,20);axs[0].plot(hh,np.log2(2**(hh-2)+1),'r--',label='Massey lower bound');axs[0].plot(hh,hh,'b:',label='$\\log_2E[G]=H$')
axs[0].set_xlabel('Shannon entropy $H$ (bit)');axs[0].set_ylabel('$\\log_2 E[G]$ (guesses)');axs[0].legend(fontsize=8)
axs[1].plot(pts[:,1],pts[:,2],'k.',ms=2);hh=np.linspace(0,8,20);axs[1].plot(hh,hh,'r--',label='upper bound $H_{1/2}$');axs[1].plot(hh,hh-np.log2(1+np.log(200)),'b:',label='lower bound ($M=200$)')
axs[1].set_xlabel('Rényi entropy $H_{1/2}=2\\log_2\\sum\\sqrt{p}$ (bit)');axs[1].legend(fontsize=8)
fig.tight_layout();fs.save(fig,'ch01_more5_guess',params=dict(npmf=len(pts)))
# ---- Q4 dice
pS=np.zeros(13);pM=np.zeros(7)
for a in range(1,7):
    for b in range(1,7):pS[a+b]+=1/36;pM[max(a,b)]+=1/36
HS=Hq(pS[2:]);HM=Hq(pM[1:]);HXY=log2(36)
print('H(S)',HS,'H(XY)',HXY,'H(XY|S)',HXY-HS,'I(S;X)',HS-log2(6),'H(M)',HM,'H(XY|M)',HXY-HM,'log2 11',log2(11))
# Huffman mean length for S
pq=[(pS[s],s) for s in range(2,13)];heapq.heapify(pq);L=0;c=100
while len(pq)>1:
    a=heapq.heappop(pq);b=heapq.heappop(pq);L+=a[0]+b[0];heapq.heappush(pq,(a[0]+b[0],c));c+=1
print('Huffman mean length S',L)
par=pS[2::2].sum();print('P(S even)',par,'H(parity)',Hq(np.array([par,1-par])),'P(S=7)',pS[7])
fig,axs=plt.subplots(1,2,figsize=(6.6,3),sharey=True)
axs[0].bar(range(2,13),pS[2:]*36,color='w',edgecolor='k');axs[0].set_xlabel('sum $S=X+Y$');axs[0].set_ylabel('number of the 36 outcomes');axs[0].text(2,5.6,f'$H(S)={HS:.3f}$ bit',fontsize=9)
axs[1].bar(range(1,7),pM[1:]*36,color='w',edgecolor='r');axs[1].set_xlabel('maximum $\\max(X,Y)$');axs[1].text(1,10.6,f'$H(\\max)={HM:.3f}$ bit',fontsize=9)
fig.tight_layout();fs.save(fig,'ch01_more5_dice',params={})
