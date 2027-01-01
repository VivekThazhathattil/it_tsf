import numpy as np
from scipy import integrate, optimize, stats, special
ln2=np.log(2)
# P456
s1,s2=1.3,0.7
f=lambda x:stats.norm.pdf(x,0,s1)*(stats.norm.logpdf(x,0,s1)-stats.norm.logpdf(x,0,s2))
print('P456a',integrate.quad(f,-20,20)[0],0.5*(s1**2/s2**2-1-np.log(s1**2/s2**2)))
l1,l2=2.0,0.5
g=lambda x:l1*np.exp(-l1*x)*(np.log(l1/l2)-(l1-l2)*x)
print('P456b',integrate.quad(g,0,50)[0],np.log(l1/l2)+l2/l1-1)
# P457
Q=np.array([.2,.3,.5]);e=np.array([.02,-.03,.01])*0.5;P=Q+e*Q
print('P457',np.sum(P*np.log(P/Q)),0.5*np.sum((P-Q)**2/Q))
# P459 counterexample search for inequality constraints
rng=np.random.default_rng(1)
def proj(q,cons,start):
    r=optimize.minimize(lambda p:np.sum(p*np.log(p/q)),start,constraints=cons,bounds=[(1e-9,1)]*len(q),method='SLSQP',options={'ftol':1e-14,'maxiter':500})
    return r.x
bad=0;worst=0
for t in range(200):
    n=4;q=rng.dirichlet(np.ones(n));h=rng.normal(size=n);g_=rng.normal(size=n)
    a=q@h+abs(rng.normal())*.5;b=q@g_+abs(rng.normal())*.5
    c0={'type':'eq','fun':lambda p:p.sum()-1}
    c1={'type':'ineq','fun':lambda p:p@h-a};c2={'type':'ineq','fun':lambda p:p@g_-b}
    Ps=proj(q,[c0,c1],q);Rs=proj(q,[c0,c1,c2],q)
    if Ps@g_>=b-1e-7: continue
    R2=proj(Ps,[c0,c1,c2],Ps)
    d=np.abs(R2-Rs).max();worst=max(worst,d)
    if d>1e-3: bad+=1
print('P459 mismatches (ineq constraints)',bad,'max diff',worst)
# P463
th=1.7
J=integrate.quad(lambda x:(stats.norm.pdf(x,0,np.sqrt(th))*(-1/(2*th)+x*x/(2*th*th))**2),-30,30)[0]
print('P463a',J,1/(2*th**2))
print('P463b',integrate.quad(lambda x:th*np.exp(-th*x)*(1/th-x)**2,0,60)[0],1/th**2)
# P467
p1=np.array([.5,.25,.25]);p2=np.array([.25,.25,.5])
print('P467',np.sum(p2*np.log2(p2/p1)),np.sum(p1*np.log2(p1/p2)))
# P468
q,p=0.3,0.6
for n in [100,400,1600]:
    pr=stats.binom.sf(np.ceil(n*p)-1,n,q)
    print('P468',n,-np.log(pr)/n,p*np.log(p/q)+(1-p)*np.log((1-p)/(1-q)))
k=np.arange(0,101);t=stats.binom.pmf(k,100,.3);print('P468 argmax over i>=60 :',60+np.argmax(t[60:]))
# P469
s,al=1.0,2.0
for n in [50,200,800]:
    pr=stats.chi2.sf(n*al**2/s**2,n);print('P469',n,-np.log(pr)/n,0.5*(al**2/s**2-1-np.log(al**2/s**2)))
# P470
Z=4+2**(1/3)+2**(-2/3);print('P470',2**(1/3)/Z,2**(-2/3)/Z,1/Z,np.log2(6/Z),np.log(6/Z))
# exact check by brute max-entropy
r=optimize.minimize(lambda p:np.sum(p*np.log(6*p)),np.ones(6)/6,constraints=[{'type':'eq','fun':lambda p:p.sum()-1},{'type':'eq','fun':lambda p:p[0]-2*p[1]}],bounds=[(1e-9,1)]*6)
print(r.x,r.fun/ln2)
# P471
for pp in [0.75,0.3]:
    x=np.arange(1,400);p0=0.5**x;p1_=(1-pp)*pp**(x-1)
    print('P471 D',np.sum(p0*np.log2(p0/p1_)),-2-np.log2(pp*(1-pp)),'thr',np.log2(pp/(1-pp))/np.log2(2*pp))
# P473
pp=.5;al=4;r_=1-1/al
print('P473',-np.log(al*(1-pp))+(al-1)*np.log((al-1)/(al*pp)),(-np.log(al*(1-pp))+(al-1)*np.log((al-1)/(al*pp)))/ln2)
for n in [50,200,800]:
    # sum of n geometrics ~ n + NegBin(n,1-p) failures ; P(S>=n*al)
    pr=stats.nbinom.sf(n*al-n-1,n,1-pp);print('P473',n,-np.log(pr)/n)
# P475
for n in range(1,12):
    st=(n/np.e)**n;print('P475',n,st<=special.factorial(n)<=n*st, special.factorial(n)<=np.e*n*st, special.factorial(n)<=np.e*np.sqrt(n)*st)
# P477
t=0.5;I=2*t*np.arctanh(t)+np.log(1-t*t);print('P477',I)
for n in [100,400,1600]:
    # Z in {-1,0,1} w.p. 1/4,1/2,1/4 ; sum = Bin(n,.5)+... X-Y sum = B1-B2 ; P(B1-B2>=n t)
    b=stats.binom.pmf(np.arange(n+1),n,.5);pr=0
    cdf=np.cumsum(b)
    for j in range(n+1):
        # B1=j, need B2<= j-ceil(nt)
        m=j-int(np.ceil(n*t))
        if m>=0: pr+=b[j]*cdf[m]
    print(n,-np.log(pr)/n)
# P478
Qd=np.array([.5,.5]);Pd=np.array([.9,.1])
lam=optimize.minimize_scalar(lambda l:np.log(np.sum(Pd**l*Qd**(1-l))),bounds=(0,1),method='bounded').x
C=-np.log(np.sum(Pd**lam*Qd**(1-lam)));print('P478',lam,C)
for n in [100,400,1600]:
    L=np.array([np.log(.9/.5),np.log(.1/.5)]);ks=np.arange(n+1);S=ks*L[0]+(n-ks)*L[1]
    pr=stats.binom.pmf(ks,n,.5)[S>0].sum();print(n,-np.log(pr)/n)
# P479
f1=lambda x:stats.norm.pdf(x,1,1);f0=lambda x:stats.norm.pdf(x,0,1);th=.5
Jm=integrate.quad(lambda x:(f1(x)-f0(x))**2/(th*f1(x)+(1-th)*f0(x)),-12,12)[0]
A=0.5;a1=stats.norm.sf(A,1,1);a0=stats.norm.sf(A,0,1)
varT=(th*a1+(1-th)*a0)*(1-(th*a1+(1-th)*a0))/(a1-a0)**2
print('P479 J',Jm,1/Jm,'Var(T) set A',varT)
# P480
m,qq,al,n=2,.3,1.0,300
k=np.arange(m+1);Qk=stats.binom.pmf(k,m,qq)
cond=[Qk[kk]*stats.binom.sf(n*al-kk-1,(n-1)*m,qq) for kk in k];cond=np.array(cond)/sum(cond)
print('P480',cond,stats.binom.pmf(k,m,al/m))
# P484
N=400000;n=3
Y=rng.random((N,n));Xa=Y/Y.sum(1,keepdims=True)
E_=rng.exponential(size=(N,n));Xb=E_/E_.sum(1,keepdims=True)
U=np.sort(rng.random((N,n-1)),1);Xc=np.diff(np.hstack([np.zeros((N,1)),U,np.ones((N,1))]),axis=1)
for nm,X in zip('abc',[Xa,Xb,Xc]):print('P484',nm,X[:,0].mean(),X[:,0].var(),np.mean(X[:,0]*X[:,1]),'target 1/3,1/18, E x1x2=1/12')
Y2=rng.random((N,2));x1=Y2[:,0]/Y2.sum(1);print('P484 n=2 P(X1<=1/4)',np.mean(x1<=.25),1/6)
