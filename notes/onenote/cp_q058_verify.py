import numpy as np
from scipy import integrate, optimize, stats
# Q1163: h(Y|X) <= h(Y), but h(Y|X=x) can exceed h(Y)
p,s=0.01,100.0
f=lambda y:(1-p)*stats.norm.pdf(y)+p*stats.norm.pdf(y,scale=s)
hY=-integrate.quad(lambda y:f(y)*np.log(f(y)),-2000,2000,points=[-5,0,5],limit=500)[0]
h0=0.5*np.log(2*np.pi*np.e); h1=0.5*np.log(2*np.pi*np.e*s**2)
print('Q1163 hY',hY,'h(Y|X=0)',h0,'h(Y|X=1)',h1,'h(Y|X)',(1-p)*h0+p*h1,'H(X)',-(p*np.log(p)+(1-p)*np.log(1-p)))
# Q1168: bivariate Gaussian rho=0.8
r=0.8
def g(y,x):
    q=np.exp(-(x*x-2*r*x*y+y*y)/(2*(1-r*r)))/(2*np.pi*np.sqrt(1-r*r))
    return q*np.log(q/(stats.norm.pdf(x)*stats.norm.pdf(y)))
print('Q1168',integrate.dblquad(g,-8,8,-8,8)[0],-0.5*np.log(1-r*r))
# Q1175: max-entropy on [0,1] with mean 0.3
m=0.3
mean=lambda l:(np.exp(l)*(l-1)+1)/(l*(np.exp(l)-1)) if abs(l)>1e-9 else .5
lam=optimize.brentq(lambda l:(1/(1-np.exp(-l))-1/l)-m if False else (np.exp(l)/(np.exp(l)-1)-1/l)-m,-30,-0.01)
Z=(np.exp(lam)-1)/lam; fs=lambda x:np.exp(lam*x)/Z
h=-integrate.quad(lambda x:fs(x)*np.log(fs(x)),0,1)[0]
hb=stats.beta(2,4.6667).entropy()
print('Q1175 lam',lam,'h*',h,'beta same mean',hb,'uniform',0.0, 'mean check',integrate.quad(lambda x:x*fs(x),0,1)[0])
# Q1181: three-level system E=0,1,2 (units kT-free), mean energy U=0.8
E=np.array([0,1,2.]);U=0.8
b=optimize.brentq(lambda b:(E*np.exp(-b*E)).sum()/np.exp(-b*E).sum()-U,0.01,10)
pp=np.exp(-b*E)/np.exp(-b*E).sum();print('Q1181 beta',b,pp,-(pp*np.log(pp)).sum())
q=np.array([.5,.3,.2]);print('uniform-ish alt entropy',-(q*np.log(q)).sum(),'mean',(q*E).sum())
# Maxwell: <1/2 m v^2>=3/2 kT with m=kT=1
v=np.random.default_rng(0).normal(size=(10**6,3));print('KE',0.5*(v**2).sum(1).mean(), 'mean speed',np.linalg.norm(v,axis=1).mean(),np.sqrt(8/np.pi))
# Q1183: die with prior q (loaded die) and mean 4.5
k=np.arange(1,7.);qd=np.array([.3,.2,.15,.15,.1,.1])
def pst(l):w=qd*np.exp(l*k);return w/w.sum()
l=optimize.brentq(lambda l:(k*pst(l)).sum()-4.5,-5,5);P=pst(l)
print('Q1183 lam',l,P,'D(P||q)',(P*np.log(P/qd)).sum())
u=np.exp(l*0)  # uniform prior version
def pu(l):w=np.exp(l*k);return w/w.sum()
l2=optimize.brentq(lambda l:(k*pu(l)).sum()-4.5,-5,5);print('uniform prior',pu(l2),l2)
# Q1184: maxent process with R0=1,R1=0.5 -> AR(1) phi=.5, innovation var 1-.25
phi=.5;s2=1-phi**2
th=np.linspace(-np.pi,np.pi,200001);S=s2/np.abs(1-phi*np.exp(1j*th))**2
print('Q1184 R0',np.trapezoid(S,th)/(2*np.pi),'R1',np.trapezoid(S*np.cos(th),th)/(2*np.pi),'rate nats',0.5*np.log(2*np.pi*np.e*s2),'via Kolmogorov',0.5*np.log(2*np.pi*np.e)+np.trapezoid(0.5*np.log(S),th)/(2*np.pi))
# Q1164: Gaussian parameter with n obs
tau2,sig2,n=4.,1.,5;pv=1/(1/tau2+n/sig2);print('Q1164 post var',pv,'I nats',0.5*np.log(tau2/pv),0.5*np.log(1+n*tau2/sig2))
# Q1173: conjugate Gaussian ELBO: z~N(0,1), x|z~N(z,1), x=1.5; q=N(m,s2)
x=1.5;logev=stats.norm.logpdf(x,0,np.sqrt(2));m,s2=0.4,0.3
elbo=-0.5*np.log(2*np.pi)-0.5*(m*m+s2)-0.5*np.log(2*np.pi)-0.5*((x-m)**2+s2)+0.5*np.log(2*np.pi*np.e*s2)
pm,ps2=x/2,.5;KL=0.5*(np.log(ps2/s2)+(s2+(m-pm)**2)/ps2-1)
print('Q1173',logev,elbo+KL,elbo,KL)
# Q1174: Gaussian R(D)
print('Q1174 C P/N=15',0.5*np.log2(16),'R(D=sigma2/4)',0.5*np.log2(4))
