import heapq, itertools, math, random
import numpy as np
from fractions import Fraction as F
def huff(p,D=2):
    p=list(p); m=len(p); extra=0
    while (m+extra-1)%(D-1): extra+=1
    h=[(x,i,[i] if i<m else []) for i,x in enumerate(p+[0]*extra)]
    heapq.heapify(h); l=[0]*(m+extra); cnt=len(h)
    while len(h)>1:
        grp=[heapq.heappop(h) for _ in range(D)]
        s=sum(g[0] for g in grp); ids=[]
        for g in grp:
            ids+=g[2]
            for i in g[2]: l[i]+=1
        cnt+=1; heapq.heappush(h,(s,cnt,ids))
    return l[:m]
def H(p): return -sum(x*math.log2(x) for x in p if x>0)
def L(p,l): return sum(a*b for a,b in zip(p,l))
print("P322 root",np.roots([1,-2,-2,-2]), [2/3+2/9+2/27, 1+.5+.25])
p=[.49,.26,.12,.04,.04,.03,.02]; print("P324",huff(p),L(p,huff(p)),huff(p,3),L(p,huff(p,3)),H(p),H(p)/math.log2(3))
p=[5/15,3/15,3/15,2/15,2/15]; l=huff(p); print("P325",l,L(p,l)*15,L([.2]*5,huff([.2]*5)),H([.2]*5))
p=[x/21 for x in range(1,7)]; print("P334",huff(p),L(p,huff(p)),huff(p,3),L(p,huff(p,3)),H(p))
p=[.3,.3,.2,.1,.1]; print("P335",huff(p),L(p,huff(p)),H(p)); q=[.25,.25,.25,.125,.125]; print(L(q,[2,2,2,3,3]),H(q))
p=[.5,.25,.1,.05,.05,.05]; print("P336",huff(p),L(p,huff(p)),huff(p,4),L(p,huff(p,4)),H(p))
p=[x/41 for x in (10,9,8,7,7)]; print("P337a",huff(p),L(p,huff(p))*41,L(p,huff(p)),H(p))
for n in (6,12):
    p=[0.9*0.1**i for i in range(n)]; p[-1]+=1-sum(p); print("P337b trunc",n,sorted(huff(p)))
print("geo L",1/0.9,"H",H([.9,.1])/0.9)
p=[1/3,1/3,1/4,1/12]; print("P332",huff(p),L(p,[1,2,3,3]),L(p,[2]*4),[math.ceil(math.log2(1/x)) for x in p],H(p))
print("P333",2**37.5)
for m in range(1,40):
    k=int(math.floor(math.log2(m))); Lm=k+2-2**(k+1)/m
    l=huff([1/m]*m); assert abs(Lm-L([1/m]*m,l))<1e-9
t=2*math.log(2); print("P344",2-2/t-math.log2(t),t)
rho=lambda m:(int(math.log2(m))+2-2**(int(math.log2(m))+1)/m)-math.log2(m)
print([(m,round(rho(m),4)) for m in (3,5,6,7,11,12,23)])
best=max(range(2**12,2**13),key=rho); print(best,best/2**12,rho(best))
p=np.array([1/2,1/4,1/8,1/16,1/16]);q=np.array([1/2,1/8,1/8,1/8,1/8]);l1=np.array([1,2,3,4,4]);l2=np.array([1,3,3,3,3])
print("P350",H(p),H(q),(p*np.log2(p/q)).sum(),(q*np.log2(q/p)).sum(),p@l1,q@l2,p@l2,q@l1)
p=np.array([8,6,4,2,2,1])/23; print("P352",(p*[1,2,3,4,5,5]).sum()*23, huff(p),L(p,huff(p))*23,H(p))
p=[.6,.3,.1]; print("P353",huff(p),L(p,huff(p)),[math.ceil(math.log2(1/x)) for x in p])
for D in range(2,12): print(D,sum(x*math.ceil(math.log(1/x,D)-1e-12) for x in p),L(p,huff(p,D)),end='; ')
print()
P=np.array([[.5,.25,.25],[.25,.5,.25],[0,.5,.5]]); w,v=np.linalg.eig(P.T); mu=np.real(v[:,np.argmax(np.real(w))]); mu/=mu.sum(); print("P328",mu,np.array([1.5,1.5,1])@mu,sum(mu[i]*H(P[i]) for i in range(3)))
for m in (3,10,100):
    c=1/sum(1/(i+2) for i in range(1,m+1)); p=np.array([c/(i+2) for i in range(1,m+1)]); i=np.arange(1,m+1)
    Lt=(p*np.log2(i/2+1)).sum(); Ls=(p*np.ceil(np.log2(i/2+1))).sum(); print("P351",m,H(p)-Lt,math.log2(2/c),H(p)-Ls, p.sum(), [int(math.ceil(math.log2(j/2+1))) for j in range(1,8)],[int(math.floor(math.log2(j+1))) for j in range(1,8)])
print("P351c",(1+1+2)/3,H([1/3]*3))
def sp(C):
    C=set(C); dang=lambda A,B:{b[len(a):] for a in A for b in B if b.startswith(a) and a!=b}
    S=dang(C,C); allS=set(S); fr=set(S)
    while fr:
        new=set()
        for s in fr: new|=dang(C,{s})|dang({s},C)
        new-={''}; new-=allS; allS|=new; fr=new
    return sorted(allS), not (allS&C)
for C in (["0","10","11"],["0","01","11"],["0","01","10"],["0","01"],["00","01","10","11"],["110","11","10"],["110","11","100","00","10"]): print("P347",C,sp(C))
def parses(C,s):
    if s=='': return 1
    return sum(parses(C,s[len(c):]) for c in C if s.startswith(c))
for C in (["0","01","11"],["110","11","100","00","10"],["0","01","10"]):
    bad=[''.join(t) for n in range(1,10) for t in itertools.product('01',repeat=n) if parses(C,''.join(t))>1]; print("amb",C,bad[:3])
random.seed(1)
def gen(p):
    n=0
    while True:
        n+=1; z=int(random.random()<0.5); bit=int(math.floor(p*2**n))%2
        if z!=bit: return (1 if bit==1 else 0), n
res=[gen(0.3) for _ in range(200000)]; print("P355",np.mean([r[0] for r in res]),np.mean([r[1] for r in res]))
pp=np.array([.5,.25,.25]); cc=np.array([1,1,4.]); q=pp*cc/(pp*cc).sum(); cs=(pp*cc*np.log2(1/q)).sum(); print("P340",q,cs,(pp*cc).sum()*H(q))
l=huff(q); print((pp*cc*l).sum(), cs+(pp*cc).sum())
Ts=[0,0,1,3]; print("P354",math.log2(sum(2**t for t in Ts)))
def greedy(Ts):
    h=sorted(Ts)
    while len(h)>1:
        a,b=h[0],h[1]; h=sorted(h[2:]+[max(a,b)+1])
    return h[0]
print(greedy(Ts))
