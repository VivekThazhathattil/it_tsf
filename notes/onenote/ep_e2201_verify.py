import numpy as np, itertools, math
from scipy.optimize import minimize_scalar, brentq, minimize
from scipy import integrate, stats
h=lambda p: 0 if p<=0 or p>=1 else -p*np.log2(p)-(1-p)*np.log2(1-p)
print('h(.75),h(.4)',h(.75),h(.4))
# PS2.5
print('PS2.5', h(.1), 0.2*1+0.8*0)
# PS3.10 example
P=np.array([.5,.25,.25]);Q=np.array([.25,.25,.5]);print('PS3.10 H,D,L',-(P*np.log2(P)).sum(),(P*np.log2(P/Q)).sum(),(P*np.ceil(-np.log2(Q))).sum())
# PS4.2/3
for k in [1,5,50,500]:
    p=math.comb(2*k,k)/4**k;print('PS4.2',k,p,1/math.sqrt(2*k+1),1/math.sqrt(math.pi*k),1/(2*k+1))
assert all(math.comb(2*k,k)>=math.comb(2*k,l) for k in range(1,30) for l in range(2*k+1))
# PS4.4 binary n=20 P=(.3,.7)
n=20;pp=.3;pr=[math.comb(n,j)*pp**j*(1-pp)**(n-j) for j in range(n+1)];print('PS4.4 argmax j',np.argmax(pr),n*pp)
# PS4.10
def D(p,q):p=np.array(p);q=np.array(q);return (p*np.log2(p/q)).sum()
print('PS4.10',D([.9,.1],[.5,.5]),D([.5,.5],[.9,.1]), D([.5,.5],[.25,.75]),D([.25,.75],[.5,.5]))
# PS5.2,5.3
from scipy.stats import poisson
l,m=3.,5.;k=np.arange(0,200)
print('PS5.3',(poisson.pmf(k,l)*(poisson.logpmf(k,l)-poisson.logpmf(k,m))).sum(), l*np.log(l/m)-l+m, m*np.log(m/l)-m+l)
s1,s0=2.,1.
f=lambda x:stats.norm.pdf(x,0,s1)*(stats.norm.logpdf(x,0,s1)-stats.norm.logpdf(x,0,s0))
print('PS5.2',integrate.quad(f,-40,40)[0],.5*(s1**2/s0**2-1-np.log(s1**2/s0**2)),.5*(s0**2/s1**2-1-np.log(s0**2/s1**2)))
for hh in [1e-1,1e-2]:
    print('PS5.5',hh,.5*((1+hh)-1-np.log(1+hh)),hh**2/4,(1)*np.log(1/(1+hh/1))*0+ (lambda lam,mu: lam*np.log(lam/mu)-lam+mu)(2.,2.+hh),hh**2/(2*2.))
# PS5.7 die
x=np.arange(1,7)
g=lambda t:(x*np.exp(t*x)).sum()/np.exp(t*x).sum()-5
t=brentq(g,0,5);p=np.exp(t*x);p/=p.sum();print('PS5.7',t,np.exp(t),p,-(p*np.log2(p)).sum(),np.log2(6)-(-(p*np.log2(p)).sum()))
q=np.array([.2,0,0,0,0,.8]);Hq=h(.2);print('80/20 entropy',Hq,np.log2(6)-Hq, 'D to uniform P*',np.log2(6)-(-(p*np.log2(p)).sum()))
# PS7.5 Hamming
Hm=np.array([[1,0,1,0,1,0,1],[0,1,1,0,0,1,1],[0,0,0,1,1,1,1]])
syn=lambda v:tuple(Hm@v%2)
code=[v for v in itertools.product([0,1],repeat=7) if not any(Hm@np.array(v)%2)]
print('PS7.5 codewords',len(code))
tab={}
for e in [0]+[1<<i for i in range(7)]:
    ev=np.array([(e>>i)&1 for i in range(7)]);tab[syn(ev)]=ev
ok=0
for c in code:
    for e in [0]+[1<<i for i in range(7)]:
        ev=np.array([(e>>i)&1 for i in range(7)]);y=(np.array(c)+ev)%2
        ok+= (tuple((y+tab[syn(y)])%2)==tuple(c))
print('decoded ok',ok,'of',16*8,'; capacity',7-3)
# PS7.6
F=[1,2]
for i in range(2,2000):F.append(F[-1]+F[-2])
print('PS7.6',math.log(F[-1])/2000, math.log((1+5**.5)/2), math.log2(F[1999])/1999,np.log2((1+5**.5)/2))
# PS7.9 Z-channel
def Cz(e):
    f=lambda p:-(h(p*e)-p*h(e)); r=minimize_scalar(f,bounds=(1e-12,1),method='bounded',options={'xatol':1e-13});return -r.fun,r.x
hn=lambda p:-p*np.log(p)-(1-p)*np.log(1-p)
def Czn(e):
    f=lambda p:-(hn(p*e)-p*hn(e)); r=minimize_scalar(f,bounds=(1e-12,1),method='bounded',options={'xatol':1e-13});return -r.fun,r.x
for e in [.1,.01,.001,1e-4,1e-6]:
    c,p=Czn(e);print('PS7.9',e,c/e,p,1/np.e, Cz(e)[0]/e,np.log2(np.e)/np.e)
# PS10.3
sg=1.;a=np.sqrt(2/np.pi);Dq=integrate.quad(lambda x:stats.norm.pdf(x)*(x-a*np.sign(x))**2,-12,12,points=[0])[0];print('PS10.3',a,Dq,1-2/np.pi,.25,Dq/.25,10*np.log10(Dq/.25))
# PS10.5
xs=np.linspace(0,1,101);worst=min(1-y+np.exp(-m*x)-(1-x*y)**m for x in xs for y in xs for m in range(1,30));print('PS10.5 min slack',worst)
# PS10.6
def I6(q):return h((1-q)/2)-h(q)/2
Ds=np.linspace(0,.5,6);print('PS10.6',[(d,h(.5-d)-h(2*d)/2) for d in Ds])
# check monotone of I in q
qs=np.linspace(0,1,101);print('mono',np.all(np.diff([I6(q) for q in qs])<=1e-12))
# PS10.7 via Blahut-Arimoto
def ba(px,dmat,s,it=3000):
    q=np.ones(dmat.shape[1])/dmat.shape[1]
    for _ in range(it):
        W=q*np.exp(-s*dmat);W/=W.sum(1,keepdims=True);q=px@W
    Dv=(px[:,None]*W*dmat).sum();Wl=np.where(W>0,W,1);Iv=(px[:,None]*W*np.log2(Wl/q)).sum();return Dv,Iv,W,q
def par(a,b,s):
    u=np.exp(-s*a);v=np.exp(-s*b)
    Z0=(1-u*v)/(2*(1-v));Z1=(1-u*v)/(2*(1-u))
    # q0+u q1=Z0, q0+q1=1
    q1=(Z0-1)/(u-1);q0=1-q1
    al=q1*u/Z0;be=q0*v/Z1
    Dv=(a*al+b*be)/2;qq=(al+1-be)/2
    I=h(qq)-(h(al)+h(be))/2
    R2=-s*Dv/np.log(2)-(np.log2(Z0)+np.log2(Z1))/2
    return Dv,I,R2,al,be,q0,Z0,Z1
a,b=1.,3.
for s in [.3,1,2.5]:
    Dv,I,R2,al,be,q0,Z0,Z1=par(a,b,s);dm=np.array([[0,a],[b,0]]);Db,Ib,W,q=ba(np.array([.5,.5]),dm,s)
    print('PS10.7',s,Dv,I,R2,'BA',Db,Ib,'q0',q0,q[0])
# PS10.8
m=4
for s in [.5,1.5]:
    dm=1-np.eye(m);Db,Ib,W,q=ba(np.ones(m)/m,dm,s);print('PS10.8',Db,Ib,np.log2(m)-Db*np.log2(m-1)-h(Db))
# PS10.9
dm=np.array([[0,1e9,1],[1e9,0,1]]);
for s in [.5,1.5]:
    Db,Ib,W,q=ba(np.array([.5,.5]),dm,s);print('PS10.9',Db,Ib,1-Db)
# PS8.10
for x in [10,1,.1,.01,1e-4]:print('PS8.10',x,x/np.log2(1+x),np.log(2))
# PS8.8 numeric
W=np.array([[.9,.1,0],[.2,.5,.3]]);
def Cap(W,it=5000):
    p=np.ones(2)/2
    for _ in range(it):
        qy=p@W;d=np.array([(W[i][W[i]>0]*np.log2(W[i][W[i]>0]/qy[W[i]>0])).sum() for i in range(2)]);p=p*2**d;p/=p.sum()
    return p,d,qy
p,d,qy=Cap(W);print('PS8.8 p*',p,'D(W_x||P*)',d,'C',p@d)
# PS8.7 quick: binary X power P=1 vs gauss
P_,s2=1.,1.
print('PS8.7 gauss',.5*np.log2(1+P_/s2))
xx=np.linspace(-8,8,4001);
fy=.5*(stats.norm.pdf(xx,1,1)+stats.norm.pdf(xx,-1,1));hy=-np.trapz(fy*np.log2(fy),xx);print('binary input I',hy-.5*np.log2(2*np.pi*np.e))
print('--- extra')
s0=brentq(lambda s:1+np.exp(-s*4)-2*np.exp(-s),.05,3);print('PS10.7 at s0',par(1.,3.,s0+1e-9)[:3])
for s in [1,2.5,6]:print('PS10.7 more',s,par(1.,3.,s)[:3])
# a=b check
for s in [1.,2.]:
    Dv,I,R2=par(1.,1.+1e-9,s)[:3];print('a=b',Dv,I,1-h(Dv))
