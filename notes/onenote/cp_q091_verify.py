import numpy as np
from scipy.stats import norm
from scipy.optimize import brentq
# Q1836 lognormal dissipation, <eps>=1, sigma=1.5
s=1.5; mu=-s**2/2
p10=1-norm.cdf((np.log(10)-mu)/s)
# fraction of total dissipation from eps>10: E[eps 1{eps>c}] = 1-Phi((ln c - mu - s^2)/s)
f10=1-norm.cdf((np.log(10)-mu-s**2)/s)
print('P(eps>10<eps>)',p10,'share',f10,'eta ratio',10**-.25)
# volume fraction carrying half the dissipation
c=brentq(lambda c:1-norm.cdf((np.log(c)-mu-s**2)/s)-0.5,1e-3,1e3)
print('half-dissipation threshold',c,'volume frac',1-norm.cdf((np.log(c)-mu)/s))
# Q1840 model spectrum
C=1.5
tot=1/3+C; print('frac above k0',C/tot,'above 10k0',C*10**(-2/3)/tot,'below',1/3/tot)
L_k0=(tot**1.5)*C**1.5; print('k0 L',L_k0)
for LE in [1e3,1e4]:
    k0eta=L_k0/LE; print('L/eta',LE,'diss below k0',1.5*C*k0eta**(4/3))
print('diss below k eta=0.1',1.5*C*0.1**(4/3))
print('L/eta>360 => ReL>',360**(4/3))
# Q1844
rng=np.random.default_rng(1)
def ou(T,dt,L=1.0):
    n=int(T/dt); a=np.exp(-dt/L); x=np.empty(n); x[0]=rng.standard_normal()
    w=rng.standard_normal(n)*np.sqrt(1-a*a)
    for i in range(1,n): x[i]=a*x[i-1]+w[i]
    return x
dt=0.05
for T in [20,200]:
    res=[]
    for _ in range(100):
        x=ou(T,dt); x-=x.mean(); n=len(x)
        nl=int(8/dt)
        ac=np.array([np.dot(x[:n-k],x[k:])/(n-k) for k in range(nl)])/x.var()
        z=np.argmax(ac<=0) or nl
        Lz=np.trapezoid(ac[:z],dx=dt)
        Lf=np.trapezoid(ac[:int(3/dt)],dx=dt)
        P=np.abs(np.fft.rfft(x))**2*dt/(n)   # two-sided PSD at f
        # L = (1/2) * S(0)/var with S two-sided PSD in 1/length: int f dr = S(0)/(2 var)
        f=np.fft.rfftfreq(n,dt); S0=np.mean(P[1:6]*1.0)  # average lowest bins (2 per...)
        res.append((Lz,Lf,S0/(2*x.var())))
    r=np.array(res); print('T/L',T,'mean',r.mean(0),'std',r.std(0))
# Q1847 wake/jet exponents check
import sympy as sp
x=sp.symbols('x',positive=True); d=sp.Function('d')
print(sp.dsolve(sp.Eq(d(x)**2*d(x).diff(x),1)))
