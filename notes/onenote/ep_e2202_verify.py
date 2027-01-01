import numpy as np, sympy as sp
from scipy import stats, integrate
# PS1.10 trivial; PS4.5 triangle
rng=np.random.default_rng(1);X=rng.random((2_000_000,3));S=np.sort(X,1)
print('triangle MC',np.mean(S[:,0]+S[:,1]>S[:,2]))
x,y,z=sp.symbols('x y z',positive=True)
print('triangle exact',1-3*sp.integrate(sp.integrate(sp.integrate(1,(z,x+y,1)),(y,0,1-x)),(x,0,1)))
# PS4.1 Z=X1+X2 gamma, min Exp(2lam)
lam=1.7;E=rng.exponential(1/lam,(10**6,2));print('min mean',E.min(1).mean(),1/(2*lam),'sum var',E.sum(1).var(),2/lam**2)
# PS4.4 Jacobian (U,V)=(X+Y,X-Y): U~N(0,2(1+r)),V~N(0,2(1-r)) independent
r=0.6;Z=rng.multivariate_normal([0,0],[[1,r],[r,1]],10**6);U=Z.sum(1);V=Z[:,0]-Z[:,1]
print('cov',np.cov(U,V)[0,1],'var',U.var(),2*(1+r),V.var(),2*(1-r))
# PS4.3b chi2 with 2 dof = Exp mean 2
q=(rng.standard_normal((10**6,2))**2).sum(1);print('chi2_2 P(>3)',np.mean(q>3),np.exp(-1.5))
# PS5.5
k=np.arange(-10**7,10**7+1);C=1/np.sum(1/(1+k.astype(float)**2));print('C',C,1/(np.pi*np.cosh(np.pi)/np.sinh(np.pi)))
print('sum 1/(1+k^2) closed',float(sp.pi*sp.cosh(sp.pi)/sp.sinh(sp.pi)))
# PS6.1
n=10**6;print('PS6.1',stats.norm.sf(500500.5,500000,500),stats.norm.sf(1),stats.binom.sf(500500,n,.5))
# PS6.2 variance sum k^2 = n(n+1)(2n+1)/6 ; sum k^3 ~ n^4/4
nn=sp.symbols('n');print(sp.limit(sp.summation(sp.Symbol('k')**3,(sp.Symbol('k'),1,nn))/(nn*(nn+1)*(2*nn+1)/6)**sp.Rational(3,2),nn,sp.oo))
n=2000;ks=np.arange(1,n+1);Y=rng.choice([-1,1],(20000,n));T=np.sqrt(3)/n**1.5*(Y@ks);print('PS6.2 var',T.var(),'ks',stats.kstest(T,'norm').pvalue)
# PS6.5 check density integrates & independence by Jacobian symbolic
l,y1,y2=sp.symbols('l y1 y2',positive=True);x1=y1*y2/(1+y2);x2=y1/(1+y2)
J=sp.simplify(sp.Matrix([x1,x2]).jacobian([y1,y2]).det());print('J65',J)
f=l**2*sp.exp(-l*(x1+x2))*sp.Abs(J);print(sp.simplify(f))
y3=sp.symbols('y3',real=True);a=(y1+y3)/2;b=(y1-y3)/2
print('J66',sp.Matrix([a,b]).jacobian([y1,y3]).det())
# PS6.7 
print(sp.integrate(sp.integrate(0,(y1,0,1)),(y1,0,1)))
# conditional densities
print('f(y1|y2=1)=y1^2 e^{-y1}*...',sp.integrate(l**2*y1*sp.exp(-l*y1),(y1,0,sp.oo)))
# PS5.10 / PS5.2 d_n
d=lambda n,r: np.minimum(np.floor(r*2**n)/2**n,n)
r=np.linspace(0,5,100001);print('d_n mono',all((d(n,r)<=d(n+1,r)+1e-15).all() for n in range(1,8)),'err',np.max(np.abs(d(8,r)-r)))
f=lambda n,r: np.minimum(np.floor(r*n)/n,n)
print('f2<=f3?',(f(2,r)<=f(3,r)+1e-15).all(), 'counterex r=0.5:',f(2,0.5),f(3,0.5))
# PS6.4
rho=sp.symbols('rho');print('ok')
# PS9.3 simulation renewal reward
cyc=rng.exponential(2,10**6);rew=rng.gamma(3,1,10**6)*0+cyc**0.5;T=cyc.sum();print('RR',rew.sum()/T,np.mean(rew)/np.mean(cyc))
