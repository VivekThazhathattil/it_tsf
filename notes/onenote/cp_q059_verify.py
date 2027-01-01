import numpy as np
from scipy import integrate, stats
from scipy.special import gammaln
l2=np.log(2)
# Q1189 / MI under scaling
rho=0.8;sx,sy=1.0,2.0
hX=.5*np.log2(2*np.pi*np.e*sx**2);hY=.5*np.log2(2*np.pi*np.e*sy**2)
hXY=.5*np.log2((2*np.pi*np.e)**2*sx**2*sy**2*(1-rho**2))
print('I',hX+hY-hXY,-.5*np.log2(1-rho**2))
a,b=100,0.01
hU=hX+np.log2(a);hV=hY+np.log2(b);hUV=hXY+np.log2(a)+np.log2(b)
print('I scaled',hU+hV-hUV,'hX',hX,'hU',hU)
# Q1193
s,D=1.0,0.1
k=np.arange(-80,81);edges=(k-.5)*D
p=np.diff(stats.norm.cdf(np.append(edges,(80.5)*D)))
p=p[p>0];H=-(p*np.log2(p)).sum()
print('H(XD)',H,'approx',.5*np.log2(2*np.pi*np.e*s**2/D**2),'gap to R(D=D^2/12)',H-.5*np.log2(12*s**2/D**2),.5*np.log2(2*np.pi*np.e/12))
# Q1201
rng=np.random.default_rng(1);n=1000
r2=(rng.standard_normal((20000,n))**2).sum(1)
print('r2 mean/std',r2.mean(),r2.std(),np.sqrt(2*n),'rel',r2.std()/r2.mean(),'r',np.sqrt(r2).mean(),np.sqrt(r2).std())
print('log2 f(0)-log2 f(typ)',(n/2)*np.log2(np.e)*1)  # f(0)/f(typ)=e^{n/2}
print('P(r<0.9 sqrt n)',(r2<.81*n).mean(),' chi2 cdf',stats.chi2.cdf(.81*n,n))
# Q1202
for n in (10,100,1000):
    lv=lambda r2_:  (n/2)*np.log(np.pi)-gammaln(n/2+1)+(n/2)*np.log(r2_)
    print(n,'cover',(lv(1.0)-lv(0.1))/(n*l2)/1,'0.5log2(1/D)=',.5*np.log2(10),'pack',(lv(16.)-lv(1.))/(n*l2),'C',.5*np.log2(16))
# Q1203 AR(1)
phi=0.9
Kn=lambda n:phi**np.abs(np.subtract.outer(np.arange(n),np.arange(n)))
for n in (5,50,500):
    sign,ld=np.linalg.slogdet(Kn(n));print(n,'h/n',(.5*n*np.log2(2*np.pi*np.e)+.5*ld/l2)/n)
print('closed',.5*np.log2(2*np.pi*np.e*(1-phi**2)))
w=np.linspace(-np.pi,np.pi,200001);S=(1-phi**2)/(1-2*phi*np.cos(w)+phi**2)
print('Szego',.5*np.log2(2*np.pi*np.e)+.5*np.trapz(np.log2(S),w)/(2*np.pi))
n=20000;x=np.empty(n);x[0]=rng.standard_normal()
for t in range(1,n):x[t]=phi*x[t-1]+np.sqrt(1-phi**2)*rng.standard_normal()
nll=.5*np.log2(2*np.pi)+x[0]**2/2*np.log2(np.e)
nll+=((n-1)*(.5*np.log2(2*np.pi*(1-phi**2)))+((x[1:]-phi*x[:-1])**2/(2*(1-phi**2))).sum()*np.log2(np.e))
print('sample -1/n log f',nll/n)
# Q1204
print('int 1/(x ln^2x)',integrate.quad(lambda u:np.exp(-u)*0+1/u**2,1,np.inf)[0]) # u=ln x, f dx = du/u^2
for U in (1e2,1e4,1e8):print('partial h up to ln x=',U,'~ ln U =',np.log(U),' +',integrate.quad(lambda u:2*np.log(u)/u**2,1,U)[0])
g=1.0;hc=integrate.quad(lambda x:-stats.cauchy.pdf(x)*stats.cauchy.logpdf(x),-np.inf,np.inf)[0]
print('Cauchy h nats',hc,np.log(4*np.pi))
# Q1206
mu,sg=0.5,0.7
f=lambda y:stats.lognorm.pdf(y,s=sg,scale=np.exp(mu))
hL=integrate.quad(lambda y:-f(y)*np.log(f(y)),0,np.inf)[0]
print('h(Y)',hL,'h(X)+mu',.5*np.log(2*np.pi*np.e*sg**2)+mu)
