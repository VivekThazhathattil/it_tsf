import numpy as np, zlib, lzma, bz2
from scipy.special import gammaln, comb
from scipy.stats import binom, norm
h=lambda p:-p*np.log2(p)-(1-p)*np.log2(1-p)
p=0.1; H=h(p); print("H",H)
# Q800/Q803: Bernoulli(.1) typical set
def typ(n,eps):
    k=np.arange(n+1); s=(k*np.log2(1/p)+(n-k)*np.log2(1/(1-p)))/n
    m=np.abs(s-H)<=eps
    return k[m],m
for n,eps in [(100,0.05),(1000,0.05),(100,0.1)]:
    k,m=typ(n,eps); size=comb(n,k).sum() if n<=100 else np.logaddexp.reduce(gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1))/np.log(2)
    if n<=100: size=np.log2(size)
    pt=binom.pmf(k,n,p).sum(); print(n,eps,"k range",k.min(),k.max(),"log2|A|",size,"rate",size/n,"P(A)",pt,"upper n(H+eps)",n*(H+eps))
# block Huffman rates for n=1,2,3,4 blocks
import heapq
def huff(pr):
    hq=[(x,i) for i,x in enumerate(pr)]; heapq.heapify(hq); L=0; c=len(pr)
    while len(hq)>1:
        a=heapq.heappop(hq); b=heapq.heappop(hq); L+=a[0]+b[0]; heapq.heappush(hq,(a[0]+b[0],c)); c+=1
    return L
for b in [1,2,3,4,8]:
    pr=[p**k*(1-p)**(b-k) for k in range(b+1) for _ in range(int(comb(b,k)))]
    print("huff block",b,huff(pr)/b)
# Q807 arithmetic: l=ceil(-log p)+1
for n in [10,100,1000]:
    k=np.arange(n+1); lp=k*np.log2(1/p)+(n-k)*np.log2(1/(1-p)); l=np.ceil(lp)+1
    print("arith n",n,(binom.pmf(k,n,p)*l).sum()/n, "H+2/n",H+2/n)
# Q805: exact minimal rate vs normal approx, delta=0.01
V=p*(1-p)*np.log2((1-p)/p)**2; print("V",V)
for n in [100,1000,10000]:
    # smallest set of seqs with prob>=1-delta: take highest-prob (small k) first
    delta=0.01; k=np.arange(n+1); lg=gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)
    pk=binom.pmf(k,n,p); cum=0; cnt=0
    for kk in k:
        pm=binom.pmf(kk,n,p)/np.exp(lg[kk]) if True else 0
        full=binom.pmf(kk,n,p)
        if cum+full>=1-delta:
            need=(1-delta-cum)/pm  # sequences needed in this level
            cnt=np.logaddexp(cnt if cnt else -np.inf, np.log(need)) if cnt else np.log(need); break
        cum+=full; cnt=np.logaddexp(cnt,lg[kk]) if cnt else lg[kk]
    exact=cnt/np.log(2)/n
    print("n",n,"exact rate",exact,"normal approx",H+np.sqrt(V/n)*norm.isf(delta),"H",H)
# Q806
print("zero-error rate log2 2 =",1,"H",H)
# Q808 compression experiment
rng=np.random.default_rng(1); pr=np.array([.7,.2,.05,.05]); Hs=-(pr*np.log2(pr)).sum(); print("H4",Hs)
for n in [10**3,10**4,10**5,10**6]:
    x=rng.choice(4,size=n,p=pr).astype(np.uint8).tobytes()
    print(n,[round(8*len(f(x))/n,3) for f in (lambda b:zlib.compress(b,9),lambda b:bz2.compress(b,9),lambda b:lzma.compress(b,preset=9))])
# Q809/810/813/816/823 BSC-type pair: X fair, Y=X xor Z, p=.1
n=100;eps=0.05;k=np.arange(n+1); s=(k*np.log2(1/p)+(n-k)*np.log2(1/(1-p)))/n; HXY=1+H
m=np.abs(s-H)<=eps; print("k typ",k[m].min(),k[m].max(),"P(A)",binom.pmf(k[m],n,p).sum())
A=2**n*comb(n,k[m]).sum(); print("log2|A|",np.log2(A),"/n",np.log2(A)/n,"bounds",n*(HXY-eps),n*(HXY+eps), "lower (1-eps)2^..",np.log2(1-eps)+n*(HXY-eps))
# conditional typical set size given x^n
print("log2 |A(Y|x)|",np.log2(comb(n,k[m]).sum()),"nH(Y|X)",n*H)
# info density
i=(1-s)  # i_n = 1 + ... : log p(x,y)/(p(x)p(y)) /n = (-1 -(-s... ) 
i=(-s)+1+1   # log p(xy)/n=-1-s' where s'=sample cond ent => -(H(X,Y)sample)=-(1+s); p(x)p(y)=2^{-2n}
i=2-(1+s); print("i_n range",i[m].min(),i[m].max(),"I",1-H)
# Q823 BSC(.11)
q=0.11;Hq=h(q);n=100
for eps in [0.02,0.05,0.1]:
    k=np.arange(n+1); s=(k*np.log2(1/q)+(n-k)*np.log2(1/(1-q)))/n; m=np.abs(s-Hq)<=eps
    fn=1-binom.pmf(k[m],n,q).sum(); fp=(comb(n,k[m]).sum()/2.0**n)
    print("BSC eps",eps,"FN",fn,"FP per wrong cw",fp,"bound 2^-n(I-eps)",2**(-n*(1-Hq-eps)),"R=0.4: M*FP",2**(0.4*n)*fp, "log2 M",0.4*n)
# Q820 weak vs strong
pa=np.array([.5,.25,.25]); print("H",-(pa*np.log2(pa)).sum(),"sample ent of (1/2,1/2,0):",0.5*1+0.5*2)
# Q801
print("Markov flip .1: h",H)
