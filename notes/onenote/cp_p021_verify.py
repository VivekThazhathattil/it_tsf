import numpy as np
from scipy import special, optimize, stats, integrate
L2=np.log(2)
# P485
a1,a2=2.0,0.5
k=optimize.brentq(lambda k: special.digamma(k)-np.log(k)-(a2-np.log(a1)),1e-3,1e3); th=a1/k
print('P485 k,theta',k,th, 'check',stats.gamma(k,scale=th).mean(), special.digamma(k)+np.log(th), 'h',stats.gamma(k,scale=th).entropy())
# P487
a=0.5;s2=1-a*a;print('P487 rate bits',0.5*np.log2(2*np.pi*np.e*s2),0.5*np.log2(2*np.pi*np.e))
lam=np.linspace(-np.pi,np.pi,200001);S=s2/(1.25-np.cos(lam))
print(np.trapz(S,lam)/2/np.pi,np.trapz(S*np.cos(lam),lam)/2/np.pi,0.5*np.log2(2*np.pi*np.e)+np.trapz(np.log2(S),lam)/4/np.pi)
# P488
r=np.array([.5,.25,.25]);c=np.array([2/3,1/6,1/6]);p=np.outer(r,c);print('P488',p*72,-(p*np.log2(p)).sum())
H=lambda q:-(q*np.log2(q)).sum();print(H(r),H(c),H(r)+H(c))
# P491
R=[1,.5,.2];
def mse(n,Rfull):
    K=np.array([[Rfull[abs(i-j)] for j in range(n-1)] for i in range(n-1)]);rv=np.array([Rfull[n-1-i] for i in range(n-1)])
    return Rfull[0]-rv@np.linalg.solve(K,rv)
K2=np.array([[1,.5],[.5,1]]);K3=np.array([[1,.5,.2],[.5,1,.5],[.2,.5,1]])
s=np.linalg.det(K3)/np.linalg.det(K2);print('P491 sigma2',s)
# YW extension
Y=np.array([[1,.5],[.5,1]]);ab=np.linalg.solve(Y,[.5,.2]);print('ab',ab)
Rf=[1,.5,.2]
for i in range(3,6):Rf.append(ab[0]*Rf[-1]+ab[1]*Rf[-2])
print('Rf',Rf,'mse n=5',mse(5,Rf),'n=4',mse(4,Rf))
rng=np.random.default_rng(0);worst=0
for t in range(2000):
    ext=list(R)+list(rng.uniform(-1,1,3)*0.6)
    K=np.array([[ext[abs(i-j)] for j in range(6)] for i in range(6)])
    if np.linalg.eigvalsh(K).min()>1e-9: worst=max(worst,mse(6,ext))
print('max over random valid extensions n=6',worst,' (<= sigma2)')
# P492
f=lambda l: special.iv(1,l)/special.iv(0,l)-0.5;l=optimize.brentq(f,0.01,50);print('P492 lambda',l)
# P493/501
Hb=lambda p:-(p*np.log2(p)+(1-p)*np.log2(1-p));print('P493',Hb(1/3),np.log2(3)-2/3,'P501',Hb(.25),'iid p',(1+2**-.5)/2,Hb((1+2**-.5)/2))
# P494
for P1,P2 in [(1,4)]:print('P494',.5*np.log2(2*np.pi*np.e*(P1+P2)),.5*np.log2(2*np.pi*np.e*(np.sqrt(P1)+np.sqrt(P2))**2))
# P495 numerics
def opt(alpha,seed):
    rng=np.random.default_rng(seed)
    def parts(x):
        P=np.exp(x.reshape(3,3));P/=P.sum(1,keepdims=True)
        w,v=np.linalg.eig(P.T);mu=np.real(v[:,np.argmin(abs(w-1))]);mu/=mu.sum();return P,mu
    def Hr(P,mu):return -(mu[:,None]*P*np.log(np.clip(P,1e-300,None))).sum()
    def I13(P,mu):
        P2=P@P;J=mu[:,None]*P2;m3=mu@P2;return (J*np.log(np.clip(J,1e-300,None)/np.outer(mu,m3))).sum()
    best=None
    for t in range(30):
        x0=np.clip(rng.normal(size=9)*2,-7,7)
        res=optimize.minimize(lambda x:-Hr(*parts(x)),x0,constraints=[{'type':'eq','fun':lambda x:I13(*parts(x))-alpha}],method='SLSQP',bounds=[(-8,8)]*9,options={'maxiter':500})
        if res.success and abs(I13(*parts(res.x))-alpha)<1e-6:
            if best is None or res.fun<best[0]:best=(res.fun,res.x)
    P,mu=parts(best[1]);return -best[0],P,mu
for al in [0.0,0.1,0.3,0.6,1.0]:
    h,P,mu=opt(al,1);print('P495 alpha',al,'max rate nats',h,'bound ln3-alpha',np.log(3)-al);
    if al in(0.3,1.0):print(np.round(P,3),np.round(mu,3))
print('P495 table (bits)')
for ab in [0.25,0.5,1.0,1.3]:
    h,P,mu=opt(ab*np.log(2),2);print(ab,round(h/np.log(2),4),round(np.log2(3)-ab,4))
