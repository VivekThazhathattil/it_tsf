import numpy as np, itertools
from math import comb, log2
def H(p):
    p=np.array(p,float); p=p[p>0]; return -(p*np.log2(p)).sum()
def hb(x): return H([x,1-x])
def MI(W,px):
    W=np.array(W,float); px=np.array(px,float); py=px@W
    return sum(px[i]*W[i,j]*np.log2(W[i,j]/py[j]) for i in range(len(px)) for j in range(W.shape[1]) if px[i]>0 and W[i,j]>0)
def BA(W,it=3000):
    W=np.array(W,float); n=W.shape[0]; p=np.ones(n)/n
    for _ in range(it):
        q=p@W
        D=np.array([sum(W[i,j]*np.log2(W[i,j]/q[j]) for j in range(W.shape[1]) if W[i,j]>0) for i in range(n)])
        p=p*2**D; p/=p.sum()
    return MI(W,p),p
print("P374 uniform I",MI([[1,0],[.5,.5]],[.5,.5]),"log2(5/4)",log2(1.25))
print("P377",BA([[2/3,1/3,0],[1/3,1/3,1/3],[0,1/3,2/3]]),2/3)
a,e=.15,.05
print("P378",(1-a)*(1-hb(e/(1-a))),MI([[1-a-e,e,a],[e,1-a-e,a]],[.5,.5]) if False else '')
W=[[1-a-e,a,e],[e,a,1-a-e]]  # outputs 0,erase,1 ordering: x0->(0,erase,1)
W=[[1-a-e,a,e],[e,a,1-a-e]]
print(" BA",BA(W)[0])
p=.1;n=25;eps=.2
print("P380 H(.1)",hb(.1),"I",1-hb(.1),"HXY",1+hb(.1))
ks=[k for k in range(n+1) if abs(-(( n-k)*log2(.9)+k*log2(.1))/n-hb(.1))<eps]
print(" typical k",ks,[(k,-(( n-k)*log2(.9)+k*log2(.1))/n) for k in range(0,8)])
A=sum(comb(n,k) for k in ks);pt=sum(comb(n,k)*.1**k*.9**(n-k) for k in ks)
print(" |A|",A,"P(typ)",pt,"f",A/2**n,"g",511*A/2**n,"h<=",1-pt+511*A/2**n)
q=.028;print("P381 crossover",3*.1**2*.9+.1**3,"C new/3",(1-hb(3*.01*.9+.001))/3,"orig",1-hb(.1))
# P382
p=.1
def ML_err(code):
    c=0
    for y in range(8):
        pr=[(1-p)**(3-bin(y^x).count('1'))*p**bin(y^x).count('1') for x in code]
        c+=max(pr)
    return 1-c/len(code)
best=min(itertools.combinations(range(8),4),key=ML_err);print("P382 best",[format(x,'03b') for x in best],ML_err(best),"all8",ML_err(range(8)),"2cw",ML_err([0,7]))
print(" BEC 2cw",.001*.5,"even",3*.01*.9*.5+.001*.75,"all8",sum(comb(3,e)*.1**e*.9**(3-e)*(1-2**-e) for e in range(4)))
print("P383c p=.1,q=.2",log2(2**(1-hb(.1))+2**(1-hb(.2))))
al=.1
print("P384c",8-H([1-al+al/256]+[al/256]*255),(8-H([1-al+al/256]+[al/256]*255))*12,"b",96*(1-al))
# P388
for al in [.3,.5,.8]:
    qs=np.linspace(0,1,200001);I=[hb(q*al)-q*hb(al) for q in qs[::1]]
    k=int(np.argmax(I));print("P388",al,max(I),log2(1+al*(1-al)**((1-al)/al)),qs[k],1/(al*(1+2**(hb(al)/al))))
# P389
res={}
for z2 in range(1,9):
    for z3 in range(z2+1,13):
        z=[0,z2,z3];W=np.zeros((4,4+z3))
        for x in range(4):
            for zz in z: W[x,x+zz]=1/3
        res[(z2,z3)]=BA(W,800)[0]
mn=min(res,key=res.get);mx=max(res,key=res.get);print("P389 min",mn,res[mn],"max",mx,res[mx])
print(" Z{0,1,2}",res[(1,2)])
# P391
W=[[.5,.5,0,0],[0,.5,.5,0],[0,0,.5,.5],[.5,0,0,.5]];print("P391",BA(W)[0])
print("P393 2^C",2+2**(1-hb(.1)),log2(2+2**(1-hb(.1))))
# union formula check
W=np.zeros((3,3));W[0,0]=1;W[1,1]=.9;W[1,2]=.1;W[2,1]=.1;W[2,2]=.9
print(" union check",BA(W)[0],log2(1+2**(1-hb(.1))))
print("P395 e.g. n=10:",(2**10-1)*2**(-10-np.sqrt(10)),2**-np.sqrt(10))
print("P396 p=.2: H(p)",hb(.2),"C",1-hb(.2))
# exact check I(X^n;Y^n)=1+(n-2)H(p), n=4
n=4;p=.2
px=np.zeros(2**n);jo={}
import collections
J=collections.defaultdict(float)
for x1 in (0,1):
    for z in itertools.product((0,1),repeat=n):
        pr=.5*np.prod([p if zi else 1-p for zi in z]);x=[x1];y=[]
        for i in range(n):
            y.append(x[i]^z[i])
            if i<n-1:x.append(y[i])
        J[(tuple(x),tuple(y))]+=pr
Px=collections.defaultdict(float);Py=collections.defaultdict(float)
for (x,y),v in J.items():Px[x]+=v;Py[y]+=v
I=sum(v*log2(v/(Px[x]*Py[y])) for (x,y),v in J.items());print(" I n=4",I,1+(n-2)*hb(p))
print("P397d",BA([[2/3,1/3,0],[0,1/3,2/3]])[0])
print("P397a",2-hb(.1),"b",log2(1+2**(1-hb(.1))))
print("P391 ii/i I(X;Z)")
