import numpy as np
from scipy.integrate import quad
rng=np.random.default_rng(1)
# power-law correlation: Var of time mean = 2 sigma^2/T^2 * int_0^T (T-tau) rho dtau, rho=(1+tau)^-alpha
def varmean(T,al): return 2/T**2*quad(lambda t:(T-t)*(1+t)**-al,0,T,limit=400)[0]
for al in (2.0,0.5):
    v=[varmean(T,al) for T in (100,400,1600)]
    print('alpha',al,['%.4g'%x for x in v],'ratios',v[0]/v[1],v[1]/v[2])
# exponential correlation, T_I=1
print('exp, T=100: CLT std',np.sqrt(2/100))
# AR(1) discretisation of OU: dt=0.1, T_I=1 ; coverage of CLT interval
dt=0.1;T=100;n=int(T/dt);a=np.exp(-dt);R=2000
x=np.empty((R,n));x[:,0]=rng.standard_normal(R)
for i in range(1,n):x[:,i]=a*x[:,i-1]+np.sqrt(1-a*a)*rng.standard_normal(R)
m=x.mean(1);s=np.sqrt(2/T);print('rms err',m.std(),'theory',s,'coverage 1.96s',np.mean(abs(m)<1.96*s),'naive std',1/np.sqrt(n),'coverage naive',np.mean(abs(m)<1.96/np.sqrt(n)))
# Q1808 numbers
print('ramp var',1/12,'rms',np.sqrt(1+1/12),'shedding a=0.5 var',0.5**2/2,np.sqrt(1+0.125))
print('cross term ab cos(phi)/2',0.5*0.4*np.cos(np.radians(60))/2)
print('Neff: naive',1/np.sqrt(1e5),'true',np.sqrt(2*0.05/100),'ratio',np.sqrt(2*0.05/100)*np.sqrt(1e5))
# decaying turbulence k ~ t^-1.2, window [t0,2t0]
n_=1.2;avg=(1-2**(1-n_))/((n_-1))  # mean of t^-n over [1,2] = int/1
avg=quad(lambda t:t**-n_,1,2)[0];print('window mean',avg,'value at 1',1,'at 1.5',1.5**-n_,'at 2',2**-n_)
