import numpy as np
from scipy.integrate import quad
k=0.41
def g(yp,T=1.0,damp=True,A=26.):
    l=k*yp*((1-np.exp(-yp/A)) if damp else 1.)
    return 2*T/(1+np.sqrt(1+4*T*l*l))   # solves g + l^2 g^2 = T
# Q1957: constant stress T=1
for yp in [5,30,100,1000]: print('Q1957 y+',yp,'g',g(yp),'1/(k y+)',1/(k*yp),'ratio',g(yp)*k*yp)
f=lambda y:g(y)
U=lambda y:quad(f,0,y,limit=400)[0]
for yp in [30,100,1000,10000]: print('Q1957 U+',yp,U(yp),'B=',U(yp)-np.log(yp)/k)
# undamped mixing length only
Ud=lambda y:quad(lambda s:g(s,damp=False),0,y,limit=400)[0]
for yp in [30,100,1000,10000]: print('undamped B',yp,Ud(yp)-np.log(yp)/k)
# Q1958: sensitivity
for kk in [0.38,0.41]: print('kappa',kk,'U+ at 1000 with B=5.0',np.log(1000)/kk+5.0)
for B in [5.0,5.2]: print('B',B,'U+ at y+=1000',np.log(1000)/k+B)
print('B shift from damping const A=22,26,30:',[ (lambda A:quad(lambda s:g(s,A=A),0,2000,limit=500)[0]-np.log(2000)/k)(A) for A in [22,26,30]])
# Q1959
for Re in [180,500,1000,5200,1e5]: print('Re_tau',Re,'log layer',30,0.15*Re,'ratio',0.15*Re/30)
print('rough Delta U+ ks+=100',np.log(100)/k-3.3,'ks+=1000',np.log(1000)/k-3.3)
for p in [0.001,0.005,0.02]: print('p+',p,'y+ where tau/tauw=1.1:',0.1/p,' tau/tauw at 100:',1+p*100)
print('wake 2Pi/k',2*0.55/k)
# Q1966: stress sharing channel Re_tau=1000, g + l^2 g^2 = 1-y/delta
Ret=1000.
def gg(yp): 
    T=1-yp/Ret; l=k*yp*(1-np.exp(-yp/26.)); return 2*T/(1+np.sqrt(1+4*T*l*l))
for yp in [2,5,12,30,100,300]:
    g_=gg(yp);T=1-yp/Ret;print('y+',yp,'viscous frac',g_/T,'Reynolds frac',1-g_/T,'P+',(T-g_)*g_)
ys=np.linspace(1,100,2000);P=[(1-y/Ret-gg(y))*gg(y) for y in ys];i=int(np.argmax(P));print('Pmax',P[i],'at y+',ys[i], '1/(k y+) at 30',1/(k*30))
nu=1.5e-5;ut=0.4;dn=nu/ut;print('delta_nu um',dn*1e6,'delta mm',Ret*dn*1e3)
for a,b in [(0,5),(5,30),(30,0.15*Ret),(0.15*Ret,Ret)]: print('layer mm',a*dn*1e3,b*dn*1e3)
print('t_nu',nu/ut**2,'t_delta',Ret*dn/ut)
