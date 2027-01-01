import numpy as np
from scipy.optimize import brentq
g=1.4
def AR(M): return (1/M)*((2/(g+1))*(1+(g-1)/2*M**2))**((g+1)/(2*(g-1)))
print('A/A*=2:',brentq(lambda M:AR(M)-2,1.0001,10),brentq(lambda M:AR(M)-2,1e-3,.9999))
print('A/A*=1.5 sup',brentq(lambda M:AR(M)-1.5,1.0001,10),'sub',brentq(lambda M:AR(M)-1.5,1e-3,.9999))
print('crit p ratio',(2/(g+1))**(g/(g-1)),'T',2/(g+1))
R=287.05
mfp=np.sqrt(g/R)*(2/(g+1))**((g+1)/(2*(g-1)))
print('mdot coeff',mfp)
p0=5e5;T0=300;As=np.pi*0.005**2
print('mdot',mfp*p0*As/np.sqrt(T0))
def ns(M):
    p=1+2*g/(g+1)*(M**2-1); r=(g+1)*M**2/((g-1)*M**2+2); T=p/r
    M2=np.sqrt((1+(g-1)/2*M**2)/(g*M**2-(g-1)/2))
    p0r=r**(g/(g-1))*(1/p)**(1/(g-1))  # p02/p01 = (p2/p1)*((1+.2M2^2)/(1+.2M1^2))^3.5
    p02=p*((1+(g-1)/2*M2**2)/(1+(g-1)/2*M**2))**(g/(g-1))
    return p,r,T,M2,p02
print('NS M=2',ns(2.0)); print('NS M=3',ns(3.0)); print('NS 1.2',ns(1.2))
# weak shock entropy
for M in [1.05,1.2,2]:
    p,r,T,M2,p02=ns(M); ds=-np.log(p02)  # ds/R
    print(M,'ds/R',ds,'weak formula',(g+1)/(12*g**2)*(p-1)**3)
# oblique
def tb(M,th):
    f=lambda b: 2/np.tan(b)*(M**2*np.sin(b)**2-1)/(M**2*(g+np.cos(2*b))+2)-np.tan(th)
    bs=np.linspace(np.arcsin(1/M)+1e-6,np.pi/2-1e-6,20001); v=f(bs)
    i=np.where(np.diff(np.sign(v)))[0]
    return [brentq(f,bs[k],bs[k+1]) for k in i]
for b in tb(2.0,np.radians(10)):
    Mn=2*np.sin(b); p,r,T,Mn2,p02=ns(Mn); print('beta',np.degrees(b),'Mn',Mn,'M2',Mn2/np.sin(b-np.radians(10)),'p2/p1',p,'p02',p02)
# max theta M=2
bs=np.linspace(np.arcsin(.5)+1e-4,np.pi/2,5000);M=2
th=np.arctan(2/np.tan(bs)*(M**2*np.sin(bs)**2-1)/(M**2*(g+np.cos(2*bs))+2));print('thmax',np.degrees(th.max()),np.degrees(bs[th.argmax()]))
def nu(M): 
    a=np.sqrt((g+1)/(g-1)); return a*np.arctan(np.sqrt((M**2-1)/a**2))-np.arctan(np.sqrt(M**2-1))
print('nu(2)',np.degrees(nu(2)),'nu inf',np.degrees((np.pi/2)*(np.sqrt((g+1)/(g-1))-1)))
M2=brentq(lambda M:nu(M)-nu(2.0)-np.radians(10),2,10);print('PM M2',M2,'mu1',np.degrees(np.arcsin(.5)),'mu2',np.degrees(np.arcsin(1/M2)))
print('p ratio PM',((1+.2*4)/(1+.2*M2**2))**3.5)
# fanno
def fan(M): return (1-M**2)/(g*M**2)+(g+1)/(2*g)*np.log((g+1)*M**2/(2+(g-1)*M**2))
print('fanno .5',fan(.5),'.3',fan(.3),'2',fan(2.0))
print('fanno inf',(1/g)*0+ (g+1)/(2*g)*np.log((g+1)/(g-1))-1/g)
# rayleigh
def ray0(M): return (g+1)*M**2*(2+(g-1)*M**2)/(1+g*M**2)**2
print('T0/T0* M=.3',ray0(.3),'M=.5',ray0(.5),'M=2',ray0(2))
print('ssonic atm',np.sqrt(g*R*293.15),'water 1480')
print('N iso',np.sqrt(9.81**2/(1004*216.65)))
print('Ro/ ek', np.sqrt(1e-6/1.047))
# Hinze
print('hinze', 0.725*(0.072/1000)**0.6*1**-0.4)
print('Re_eddy mean thinking: crocco')
