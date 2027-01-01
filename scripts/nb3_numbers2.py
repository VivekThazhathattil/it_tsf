import numpy as np, math
from scipy import stats
from scipy.integrate import solve_ivp
p=np.array([1,6,15,20,15,6,1])/64; print('H binom6',-(p*np.log2(p)).sum(), 'log2 20',math.log2(20), 'distinct values 7 -> log2',math.log2(7))
J=np.array([[0,.25],[.25,.5]]); px=np.array([.25,.75]); py=np.array([.25,.75]); I=sum(J[i,j]*np.log2(J[i,j]/(px[i]*py[j])) for i in range(2) for j in range(2) if J[i,j]>0); print('I hearts spades',I)
# ABC flow
A,B,Cc=np.sqrt(3),np.sqrt(2),1.0
def abc(t,s): x,y,z=s; return [A*np.sin(z)+Cc*np.cos(y), B*np.sin(x)+A*np.cos(z), Cc*np.sin(y)+B*np.cos(x)]
def lyap(f,s0,d0=1e-8,T=200,dt=0.5,dim=3):
    s=np.array(s0,float); rng=np.random.default_rng(0); v=rng.standard_normal(dim); v=v/np.linalg.norm(v)*d0; t=0; acc=0
    s2=s+v
    for i in range(int(T/dt)):
        a=solve_ivp(f,[t,t+dt],s,rtol=1e-10,atol=1e-12).y[:,-1]; b=solve_ivp(f,[t,t+dt],s2,rtol=1e-10,atol=1e-12).y[:,-1]; t+=dt
        d=np.linalg.norm(b-a); acc+=math.log(d/d0); s=a; s2=a+(b-a)*d0/d
    return acc/T
print('ABC lyap',lyap(abc,[0.3,0.5,0.7]), 'ABC lyap other IC', lyap(abc,[2,1,4]))
A_,om=0.1,2*np.pi/10
def dg(t,X,e):
    x,y=X; s=e*np.sin(om*t); f=s*x*x+(1-2*s)*x; fp=2*s*x+1-2*s
    return [-np.pi*A_*np.sin(np.pi*f)*np.cos(np.pi*y),np.pi*A_*np.cos(np.pi*f)*np.sin(np.pi*y)*fp]
for e in (0.0,0.25): 
    print('DG',e,[lyap(lambda t,s:dg(t,s,e),ic,dim=2,T=400,dt=1.0) for ic in ([0.3,0.4],[1.0,0.5],[1.7,0.8])])
