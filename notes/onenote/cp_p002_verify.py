import numpy as np, sympy as sp
# uniform
x=sp.symbols('x');m=sp.integrate(x/(2),(x,-1,1)); print(sp.integrate(x**4/2,(x,-1,1))/(sp.integrate(x**2/2,(x,-1,1)))**2)
# gamma
al=sp.symbols('alpha',positive=True)
for n in range(3): print(n,sp.simplify(sp.gamma(n+al)/(al**n*sp.gamma(al))))
rng=np.random.default_rng(1)
# kurtosis of mean, exponential (kurt 9), N=10 -> 3+6/10=3.6
U=rng.exponential(size=(400000,10)).mean(1);z=U-U.mean();print(np.mean(z**4)/np.var(U)**2)
# Cholesky
C=np.array([[4,1.2],[1.2,1.0]]);L=np.linalg.cholesky(C);print(L);X=np.array([1,2])[:,None]+L@rng.standard_normal((2,10**6));print(X.mean(1),np.cov(X))
# whitening
w,Q=np.linalg.eigh(C);Ch=Q@np.diag(w**-.5)@Q.T;print(np.cov(Ch@(X-np.array([[1],[2]]))))
# P36
u=rng.standard_normal(10**6);print(np.cov(u,abs(u))[0,1], np.corrcoef(u**2,abs(u))[0,1])
# P34
b_,c_=2.,1.;U1=rng.standard_normal(10**6)*1.5;U3=rng.standard_normal(10**6)*2;U2=3+b_*U1+c_*U3;print(np.corrcoef(U1,U2)[0,1],b_/np.sqrt(b_**2+c_**2*4/2.25))
# P29
print(0.3*0.7)
# P50 check: OU not differentiable; use R=exp(-s^2/2): u'^2=1
print(2*np.pi**-.5)
