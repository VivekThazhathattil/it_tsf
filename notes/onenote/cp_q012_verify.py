import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
# Q182 Green series vs closed form, L=1
x,xi=0.3,0.6; n=np.arange(1,20001)
print('Green',2*np.sum(np.sin(n*np.pi*x)*np.sin(n*np.pi*xi)/(n*np.pi)**2),x*(1-xi))
# Q183 Rayleigh trial
num=quad(lambda x:(1-2*x)**2,0,1)[0]; den=quad(lambda x:(x*(1-x))**2,0,1)[0]; print('Rayleigh',num/den,np.pi**2,num/den/np.pi**2-1)
# Q187
d=0.5; print('zeta from delta',d/np.sqrt(4*np.pi**2+d**2))
z=0.1; print('delta z=.1',2*np.pi*z/np.sqrt(1-z*z))
# Q185/189 settling (2%) and overshoot, x0=1,v0=0, wn=1
def x_of(z,t):
    if z<1:
        wd=np.sqrt(1-z*z); return np.exp(-z*t)*(np.cos(wd*t)+z/wd*np.sin(wd*t))
    if z==1: return (1+t)*np.exp(-t)
    s=np.sqrt(z*z-1); r1=-z+s; r2=-z-s
    return (r1*np.exp(r2*t)-r2*np.exp(r1*t))/(r1-r2)*(-1)*(-1) if False else (-r2*np.exp(r1*t)+r1*np.exp(r2*t))/(r1-r2)
t=np.linspace(0,200,2000001)
for z in [0.1,0.4,0.7,0.8,1,2,5]:
    xx=x_of(z,t); idx=np.where(np.abs(xx)>0.02)[0][-1]; os=(xx.min()<0)*(-xx.min()) if z<1 else 0
    print('z',z,'Ts(2%)',t[idx+1],'overshoot',os, 'formula',np.exp(-np.pi*z/np.sqrt(1-z*z)) if z<1 else 0)
zs=np.linspace(0.3,1.2,901); Ts=[]
for z in zs:
    xx=x_of(z,t[:400001]); Ts.append(t[np.where(np.abs(xx)>0.02)[0][-1]+1])
print('best z for 2% settling',zs[np.argmin(Ts)],min(Ts))
# Q191/192
for z in [0.05,0.1,0.3]:
    r=np.linspace(0.01,2,2000001); M=1/np.sqrt((1-r**2)**2+(2*z*r)**2)
    print('z',z,'rpeak',r[M.argmax()],np.sqrt(1-2*z*z),'Mmax',M.max(),1/(2*z*np.sqrt(1-z*z)),'M(1)',1/(2*z))
    rp=np.sqrt(1-2*z*z+2*z*np.sqrt(1+z*z)); rm=np.sqrt(1-2*z*z-2*z*np.sqrt(1+z*z))
    print('  half-power (rel. M(1)) exact',rm,rp,'dr',rp-rm,'2z',2*z,'Q',1/(rp-rm),1/(2*z))
# velocity amplitude peak at r=1
z=0.2; r=np.linspace(0.01,3,300001); V=r/np.sqrt((1-r**2)**2+(2*z*r)**2); print('vel peak r',r[V.argmax()])
# phase values
for z,r in [(0.1,0.5),(0.1,1),(0.1,2)]: print('phase',z,r,np.degrees(np.arctan2(2*z*r,1-r*r)))
# Q195: resonance IC zero
wn=2.0;F=1.0;m=1.0
s=solve_ivp(lambda t,y:[y[1],F/m*np.cos(wn*t)-wn**2*y[0]],[0,10],[0,0],rtol=1e-11,atol=1e-12,dense_output=True)
tt=3.7;print('Q195',s.sol(tt)[0],F/(2*m*wn)*tt*np.sin(wn*tt))
# damped: exact amplitude F0/(c wn)
c=0.2;k=4.;m=1.
s=solve_ivp(lambda t,y:[y[1],np.cos(wn*t)-c*y[1]-k*y[0]],[0,400],[0,0],rtol=1e-10,atol=1e-12,max_step=0.01)
print('damped amp',np.abs(s.y[0][s.t>300]).max(),1/(c*wn))
# E ratio per cycle
z=0.05;wd=np.sqrt(1-z*z);Td=2*np.pi/wd
print('Eratio',np.exp(-2*2*np.pi*z/wd),1-np.exp(-4*np.pi*z),2*np.pi*2*z)
# Q181 Prufer sanity: eigenvalues of -y''=lam y on (0,pi) -> n^2, zeros n-1
# RLC example
L=1e-3;C=1e-6;print('RLC wn',1/np.sqrt(L*C),'Rc',2*np.sqrt(L/C))
# Q188 slow rate for zeta=5
z=5;print('slow',z-np.sqrt(z*z-1),1/(2*z))
