import numpy as np
from scipy.optimize import minimize
from scipy.integrate import quad
def Ibpsk(s):
    if s<1e-12:return 0.
    f=lambda z:np.exp(-z*z/2)/np.sqrt(2*np.pi)*np.log2(1+np.exp(-2*s+2*np.sqrt(s)*z))
    return 1-quad(f,-12,12,limit=200)[0]
nu=np.array([0.25,1,4,16.]);P=12
obj=lambda q:-sum(Ibpsk(a/n) for a,n in zip(q,nu))
r=minimize(obj,np.full(4,3.),method='SLSQP',bounds=[(0,P)]*4,constraints=[dict(type='eq',fun=lambda q:q.sum()-P)],options=dict(ftol=1e-12,maxiter=500))
q=r.x;print(q,-r.fun,[Ibpsk(a/n) for a,n in zip(q,nu)])
# check mmse equalization: dI/dP_i = (1/nu_i) mmse(s_i) /2 *log2e ; numeric derivative
for a,n in zip(q,nu):print((Ibpsk((a+1e-4)/n)-Ibpsk((a-1e-4)/n))/2e-4 if a>1e-3 else None)
