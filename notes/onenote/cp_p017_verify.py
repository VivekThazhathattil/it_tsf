import numpy as np
from scipy.integrate import quad
l2=np.log2
# P403(a) numeric h(Y)-log a
def Iuni(a):
    def f(y):  # density of X+Z, X~U[-1/2,1/2], Z~U[-a/2,a/2]
        lo=max(-.5,y-a/2); hi=min(.5,y+a/2); return max(hi-lo,0)/a
    pts=[-(1+a)/2,-abs(1-a)/2,abs(1-a)/2,(1+a)/2]
    h=sum(quad(lambda y:-f(y)*l2(f(y)) if f(y)>0 else 0,pts[i],pts[i+1])[0] for i in range(3))
    return h-l2(a)
for a in [.25,.5,1,2,4]:
    print('a',a,Iuni(a),(a/2*l2(np.e)-l2(a)) if a<=1 else l2(np.e)/(2*a))
# P403(c) Blahut-Arimoto on grid
def BA(a,m=None,it=3000):
    d=a/ (2*20); # grid step
    xs=np.arange(-.5,.5+1e-9,0.5/40) if m is None else m
    ys=np.arange(-.5-a/2,.5+a/2+1e-9,0.5/40/2)
    dy=ys[1]-ys[0]
    W=np.array([(np.abs(ys-x)<=a/2+1e-12).astype(float) for x in xs]); W/=W.sum(1,keepdims=True)
    p=np.ones(len(xs))/len(xs)
    for _ in range(it):
        q=p@W
        D=np.array([ (W[i][W[i]>0]*np.log(W[i][W[i]>0]/q[W[i]>0])).sum() for i in range(len(xs))])
        p=p*np.exp(D); p/=p.sum()
    q=p@W
    return sum(p[i]*(W[i][W[i]>0]*np.log2(W[i][W[i]>0]/q[W[i]>0])).sum() for i in range(len(xs))),xs,p
for a in [2,1.5,1,.5,.4,.3]:
    C,xs,p=BA(a)
    print('BA a',a,C,'1/a',1/a,'log(1+1/a)',l2(1+1/a), 'support',xs[p>1e-3].round(3))
# P404
lam=np.log(2)/80; mean=1/lam; h=l2(np.e*mean); print('mean',mean,'h',h,'n',h+l2(1000))
# P407
i=np.arange(1,200); p=2.0**-i; H=-(p*l2(p)).sum(); v=(p*i*i).sum()-(p*i).sum()**2
print('H',H,'var',v,'bound',.5*l2(2*np.pi*np.e*(v+1/12)))
p=np.array([.5,.25,.125,.125]); 
import itertools
for perm in [(0,1,2,3),(3,2,1,0),(1,0,3,2),(0,3,1,2)]:
    q=p[list(perm)];j=np.arange(1,5);v=(q*j*j).sum()-(q*j).sum()**2
    print(perm,.5*l2(2*np.pi*np.e*(v+1/12)),-(p*l2(p)).sum())
# P402
K1=np.diag([1.,4.]);K2=np.array([[2,1],[1,1.]]);L=.3
print(np.linalg.det(L*K1+(1-L)*K2),np.linalg.det(K1)**L*np.linalg.det(K2)**(1-L))
# P411
rng=np.random.default_rng(1);S,N=2.,1.
for n in [100,1000,10000]:
    for r in range(3):
        V=rng.normal(0,np.sqrt(S));x=V+rng.normal(0,np.sqrt(N),n)
        nll=.5*np.log(2*np.pi)*n+.5*((n-1)*np.log(N)+np.log(N+n*S))+.5*((x**2).sum()-S/(N+n*S)*x.sum()**2)/N
        print(n,'mean',round(x.mean(),3),"V",round(V,3),'-logf/n',nll/n/np.log(2),'h',.5*l2(2*np.pi*np.e*N))
print('pred err n=1,10,100',[N+S*N/(n*S+N) for n in (1,10,100)])
