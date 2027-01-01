import numpy as np, heapq, itertools, math
from math import log2, ceil, comb
def H(p): p=np.array(p);p=p[p>0];return float(-(p*np.log2(p)).sum())
def huff(p,D=2):
    p=list(p); n=len(p)
    while (n-1)%(D-1): p.append(0.0); n+=1
    h=[(pi,i,[i]) for i,pi in enumerate(p)]; heapq.heapify(h); L=[0]*n; c=n
    while len(h)>1:
        grp=[heapq.heappop(h) for _ in range(D)]
        s=sum(g[0] for g in grp)
        for g in grp:
            for i in g[2]: L[i]+=1
        heapq.heappush(h,(s,c,sum([g[2] for g in grp],[]))); c+=1
    return L
def avg(p,l): return sum(a*b for a,b in zip(p,l))
# Q963
p=[.5,.25,.15,.1]; sh=[ceil(-log2(x)) for x in p]; hl=huff(p)
print('Q963',H(p),sh,avg(p,sh),hl,avg(p,hl),'fixed 2')
# Q961 example
# Q964
p=[.99,.01];print('Q964',H(p),huff(p))
# Q965 block
p=[.9,.1]
for n in (1,2,3,4):
    q=[np.prod(c) for c in itertools.product(p,repeat=n)]
    l=huff(q);print('blk',n,avg(q,l)/n,H(p))
# ternary
p=[.3,.2,.2,.1,.1,.1];print('tern',huff(p,3),avg(p,huff(p,3)),H(p)/log2(3),'binary',avg(p,huff(p)))
# length limited: p=(1/2,1/4,1/8,1/16,1/16) Lmax=3
p=[1/2,1/4,1/8,1/16,1/16];print('huff',huff(p),avg(p,huff(p)))
best=min((avg(p,l),l) for l in itertools.product(range(1,4),repeat=5) if sum(2**-x for x in l)<=1);print('limit3',best)
# Q969/970/972
p=[.9,.1];sfe=[ceil(-log2(x))+1 for x in p];print('SFE',sfe,avg(p,sfe),H(p))
p=[.35,.17,.17,.16,.15]
def sf(p,idx=None):
    # Shannon-Fano: sorted desc, split to equalize
    if len(p)==1:return [0]
    best=min(range(1,len(p)),key=lambda k:abs(sum(p[:k])-sum(p[k:])))
    a=sf(p[:best]);b=sf(p[best:]);return [x+1 for x in a]+[x+1 for x in b]
ls=sf(p);print('SF',ls,avg(p,ls),'huff',huff(p),avg(p,huff(p)),'H',H(p),'SFE',avg(p,[ceil(-log2(x))+1 for x in p]),'Sh',avg(p,[ceil(-log2(x)) for x in p]))
# Q968 prefix-free check generic random
rng=np.random.default_rng(1)
for _ in range(200):
    m=rng.integers(2,9);q=rng.dirichlet(np.ones(m));F=np.concatenate([[0],np.cumsum(q)[:-1]]);Fb=F+q/2
    ls=[ceil(-log2(x))+1 for x in q];cw=[]
    for f,l in zip(Fb,ls):cw.append(format(int(np.floor(f*2**l)),'0%db'%l))
    assert all(not b.startswith(a) for i,a in enumerate(cw) for j,b in enumerate(cw) if i!=j)
    assert sum(2.0**-l for l in ls)<=.5+1e-12
print('prefix ok')
# Q976
for p in ([1/8]*8,[.99,.01]):
    ls=[ceil(-log2(x))+1 for x in p];print('Q976',ls,avg(p,ls),H(p),huff(p))
M=6;print('M=6',ceil(log2(M))+1,log2(6))
# Q977
p=.1
for n in (1,2,5,10,20,50,100):
    L=0
    for k in range(n+1):
        pr=p**k*(1-p)**(n-k)
        L+=comb(n,k)*pr*(ceil(-log2(pr))+1)
    print('Q977',n,L/n,H([p,1-p]),2/n)
# Q975
pr=.8**3*.2;print('Q975',pr,-log2(pr),ceil(-log2(pr))+1,2+2+4+2,[ceil(-log2(x))+1 for x in (.8,.2)])
# Q962 example
p=[.5,.25,.25];print('Q962',H(p),huff(p),avg(p,huff(p)))
p=[.6,.3,.1];print(H(p),avg(p,huff(p)))
