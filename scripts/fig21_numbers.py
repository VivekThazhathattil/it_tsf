"""Numbers quoted in ch21 worked examples (printed, not plotted)."""
import numpy as np, heapq, itertools
from math import log2, ceil
# Shannon-Fano-Elias
p=[0.4,0.3,0.2,0.1]; F=0
print('SFE')
for i,pi in enumerate(p):
    Fb=F+pi/2; L=ceil(log2(1/pi))+1; bits=''; x=Fb
    for _ in range(L): x*=2; b=int(x); bits+=str(b); x-=b
    print(i+1,pi,F,Fb,L,bits); F+=pi
# arithmetic coding
pa,pb=0.8,0.2; lo,hi=0,1
for s in 'AABA':
    w=hi-lo
    if s=='A': hi=lo+w*pa
    else: lo=lo+w*pa
    print(s,lo,hi)
print('bits',ceil(log2(1/(hi-lo)))+1, -log2(0.8**3*0.2))
# LZ78
def lz78(s):
    d={'':0};w='';out=[]
    for c in s:
        if w+c in d: w+=c
        else: out.append((d[w],c)); d[w+c]=len(d); w=''
    if w: out.append((d[w[:-1]],w[-1]))
    return out
print(lz78('ABBABBABBBAABABAA'))
# BWT
s='banana$'; rots=sorted(s[i:]+s[:i] for i in range(len(s))); print(rots,''.join(r[-1] for r in rots))
# Hamming
G=np.array([[1,0,0,0,1,1,0],[0,1,0,0,1,0,1],[0,0,1,0,0,1,1],[0,0,0,1,1,1,1]])
H=np.array([[1,1,0,1,1,0,0],[1,0,1,1,0,1,0],[0,1,1,1,0,0,1]])
print((G@H.T)%2)
m=np.array([1,0,1,1]); c=m@G%2; print(c); r=c.copy(); r[5]^=1; print(r,H@r%2)
# polar BEC
z=[0.5]
for _ in range(3): z=[f for a in z for f in (2*a-a*a,a*a)]
print(np.round(z,4), np.round(1-np.array(z),4), sum(1-np.array(z)))
# RS over GF(5)
print([ (2+3*x)%5 for x in range(1,5)])
# Huffman redundancy
def huff(p):
    h=[(x,i,None) for i,x in enumerate(p)];heapq.heapify(h);c=len(p)
    L=0
    while len(h)>1:
        a=heapq.heappop(h);b=heapq.heappop(h);L+=a[0]+b[0];heapq.heappush(h,(a[0]+b[0],c,None));c+=1
    return L
print('huff',huff([.4,.2,.2,.1,.1]), -sum(x*log2(x) for x in [.4,.2,.2,.1,.1]))
# thresholds BEC (3,6)
from scipy.optimize import brentq
def conv(e,dv=3,dc=6,it=20000):
    x=e
    for _ in range(it): x=e*(1-(1-x)**(dc-1))**(dv-1)
    return x
print('thr',brentq(lambda e:conv(e)-1e-6,0.3,0.5))
