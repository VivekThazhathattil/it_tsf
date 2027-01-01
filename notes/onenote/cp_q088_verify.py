import numpy as np
from scipy.special import erf
mu=0.25
p=np.arange(1,13)
zl=p/3-mu*p*(p-3)/18; zs=p/9+2*(1-(2/3)**(p/3))
for a,b,c in zip(p,zl,zs): print(a,round(b,3),round(c,3))
print("lognormal max at p=",1.5+3/mu,"zero at p=",3+6/mu, "zeta at 13.5",13.5/3-mu*13.5*10.5/18)
print("SL z3",zs[2],"z6",zs[5],"mu_SL=2-z6",2-zs[5],"LN mu=2-z6",2-zl[5])
z2s=2/9+2*(1-(2/3)**(2/3)); z4s=4/9+2*(1-(2/3)**(4/3))
print("SL z2,z4",z2s,z4s,"F exponent in L/r:",2*z2s-z4s)
print("LN F exponent",4*mu/9,"-> Re_lambda exponent",1.5*4*mu/9,"SL ->",1.5*(2*z2s-z4s))
print("SL large p slope",1/9,"asymptote 2+p/9; p=100:",100/9+2*(1-(2/3)**(100/3)))
# moment ratio
for q in (2,3,4): print("q",q,1000**(mu*q*(q-1)/2))
# F=3/gamma
rng=np.random.default_rng(1)
for g in (1,.7,.5,.3,.1):
    u=rng.standard_normal(4_000_000)*(rng.random(4_000_000)<g); print(g,(u**4).mean()/(u**2).mean()**2,3/g)
# modulation
s=0.3;A=np.exp(s*rng.standard_normal(4_000_000));u=A*rng.standard_normal(4_000_000);print("mod F",(u**4).mean()/(u**2).mean()**2,3*np.exp(4*s*s))
# lognormal ensemble F with sigma_A: <A^4>/<A^2>^2=exp(4s^2)
print(2/3)
