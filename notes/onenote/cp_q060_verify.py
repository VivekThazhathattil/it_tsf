import numpy as np
from scipy import stats, integrate
hN=lambda s:0.5*np.log(2*np.pi*np.e*s**2)
print("hN1",hN(1))
print("chi2_1",stats.chi2(1).entropy(),"formula",hN(1)+stats.norm.expect(lambda x:np.log(abs(x))))
for s in [0.5,1,3]:
    d=stats.norm.expect(lambda x:np.log(1/np.cosh(x*s)**2)) if False else integrate.quad(lambda x:stats.norm.pdf(x,0,s)*np.log(1/np.cosh(x)**2),-40,40)[0]
    # direct h(tanh X)
    f=lambda y:stats.norm.pdf(np.arctanh(y),0,s)/(1-y**2)
    hd=integrate.quad(lambda y:-f(y)*np.log(f(y)) if f(y)>0 else 0,-1+1e-12,1-1e-12,limit=400)[0]
    print("tanh s",s,"hX",hN(s),"E ln g'",d,"sum",hN(s)+d,"direct",hd)
print("lognormal",stats.lognorm(1).entropy(),hN(1))
a=5;print("exp(aX)",stats.lognorm(a).entropy(),hN(1)+np.log(a),"(sigma=a, mean 0; note h(Y)=hX+ln a +0? )")
