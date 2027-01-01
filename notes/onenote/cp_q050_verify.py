import numpy as np, itertools, zlib, os, math
from math import comb, log2, lgamma, log, pi
H=lambda p:-sum(x*log2(x) for x in p if x>0)
# Q985
p=[.99,.01]; print('H(0.99)=',H(p))
for n in (1,2,3,4):
    # Huffman blocks via heapq
    import heapq
    probs=[.99**(n-k)*.01**k for k in range(n+1) for _ in range(comb(n,k))]
    h=[(x,i,[i]) for i,x in enumerate(probs)]; L=[0]*len(probs); heapq.heapify(h); c=len(probs)
    while len(h)>1:
        a=heapq.heappop(h); b=heapq.heappop(h)
        for i in a[2]+b[2]: L[i]+=1
        heapq.heappush(h,(a[0]+b[0],c,a[2]+b[2])); c+=1
    print('Huffman n=',n,'bits/symbol',sum(x*l for x,l in zip(probs,L))/n)
# arithmetic ideal for block n=1000 typical: -log2 P/n
# Q984 float collapse
rng=np.random.default_rng(1); L_,U_=0.0,1.0; q=0.1
x=rng.random(2000)<q
for k,b in enumerate(x,1):
    m=L_+(U_-L_)*(1-q)
    if b: L_=m
    else: U_=m
    if not L_<U_: print('float interval collapsed at symbol',k,'; 53/H =',53/H([.9,.1])); break
# Q986
print('adaptive AAAB bits',log2(20), 'formula',log2(math.factorial(5)/(6*1)))
# Q1002
n,m=10,3
cnt=sum(1 for c in itertools.product(range(n+1),repeat=m) if sum(c)==n); print('types',cnt,comb(n+m-1,m-1),(n+1)**m)
# Q1003
P=np.array([.5,.3,.2]); n=100; N=(n*P).astype(int)
lT=lgamma(n+1)-sum(lgamma(k+1) for k in N); nH=n*H(P)
sharp=nH-(len(P)-1)/2*log2(2*pi*n)-0.5*sum(log2(x) for x in P)
print('log2|T|',lT/log(2),'nH',nH,'sharp',sharp)
# Q1005
def logC(n,m):
    # m=2 or 3 exact sums
    if m==2: terms=[lgamma(n+1)-lgamma(k+1)-lgamma(n-k+1)+(k*log(k/n) if k else 0)+((n-k)*log((n-k)/n) if k<n else 0) for k in range(n+1)]
    else:
        terms=[]
        for k in range(n+1):
            for j in range(n-k+1):
                l=n-k-j; t=lgamma(n+1)-lgamma(k+1)-lgamma(j+1)-lgamma(l+1)
                for a in (k,j,l):
                    if a: t+=a*log(a/n)
                terms.append(t)
    mx=max(terms); return (mx+log(sum(math.exp(t-mx) for t in terms)))/log(2)
for m in (2,3):
    for n in (100,400):
        pred=(m-1)/2*log2(n/2)+log2(math.sqrt(pi)/math.gamma(m/2))
        print('m',m,'n',n,'log2 Cn',logC(n,m),'asympt',pred)
# worst-case two-part regret binary
n=400; 
reg=lambda k: log2(n+1)+log2(comb(n,k))-n*H([k/n,1-k/n])
print('two-part regret k=0',reg(0),'k=n/2',reg(200),'NML',logC(n,2))
# Q1007 LZ78 rate
def lz78(s):
    d={'':0};w='';c=0
    for ch in s:
        if w+ch in d: w+=ch
        else: d[w+ch]=len(d); c+=1; w=''
    return c+(1 if w else 0)
for n in (10**3,10**4,10**5,10**6):
    s=''.join('1' if r else '0' for r in rng.random(n)<0.1); c=lz78(s)
    print('LZ78 n',n,'bits/sym',c*(log2(c)+1)/n,'H',H([.9,.1]),'NML redundancy/n',0.5*log2(pi*n/2)/n)
# Q998
r=os.urandom(10**6); print('random 1MB ->',len(zlib.compress(r,9)))
print('random 20B ->',len(zlib.compress(os.urandom(20),9)),'gzip header incl? zlib small')
t=b'information '*3; print('3x information',len(t),len(zlib.compress(t,9)))
txt=(b'information '*1000); print(len(txt),len(zlib.compress(txt,9)))
