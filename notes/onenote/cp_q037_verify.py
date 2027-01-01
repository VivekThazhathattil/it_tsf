import numpy as np
from scipy.stats import norm
mu=1.;s=1.
kl=(2*mu)**2/(2*s**2)/np.log(2)
q=norm.cdf(mu/s); P0=np.array([1-q,q]);P1=np.array([q,1-q])
kq=(P0*np.log2(P0/P1)).sum()
print("KL gauss bits",kl,"after sign",kq,"ratio",kq/kl)
def D(a,b):
    a=np.array([1-a,a]);b=np.array([1-b,b]);return (a*np.log2(a/b)).sum()
p=0.1;best=0
for a in np.linspace(.001,.999,300):
  for b in np.linspace(.001,.999,300):
    if abs(a-b)<1e-9: continue
    a2=a*(1-p)+(1-a)*p;b2=b*(1-p)+(1-b)*p
    best=max(best,D(a2,b2)/D(a,b))
print("eta sup ratio",best,"(1-2p)^2",(1-2*p)**2)
# MI of X->Y->Z, X uniform, BSC(0.05) then BSC(0.1)
h=lambda x:-x*np.log2(x)-(1-x)*np.log2(1-x)
print("I(X;Y)",1-h(.05),"I(X;Z)",1-h(.05*.9+.95*.1),"bound",.64*(1-h(.05)))
# log-sum tangent check
a=np.array([.2,.5,.3]);b=np.array([.1,.1,.4]);print((a*np.log2(a/b)).sum(),a.sum()*np.log2(a.sum()/b.sum()))
