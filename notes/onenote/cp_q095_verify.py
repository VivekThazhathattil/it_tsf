import numpy as np
from scipy.integrate import quad
# Q1915: entrainment split for tanh profile F=(1+tanh eta)/2, edges at +-k
F=lambda e:(1+np.tanh(e))/2
Ct=quad(lambda e:F(e)*(1-F(e)),-30,30)[0]; print('Ctheta',Ct)
for k in (2.0,):
  I1=quad(F,-k,k)[0]; I2=quad(lambda e:F(e)**2,-k,k)[0]; print('int F',I1,'(k=%g)'%k,'int F^2',I2,'k-Ct',k-Ct)
  for r in (0,0.5,0.9):
    U1,U2=1,r; dU=U1-U2
    E1=k*U1-Ct*dU; E2=k*U2+Ct*dU
    # check against mass and momentum
    assert abs(E1+E2-k*(U1+U2))<1e-12
    M=k*(U1**2+U2**2)-Ct*dU**2
    print('r',r,'E1,E2',E1,E2,'ratio',E1/E2,'mom check',U1*E1+U2*E2-M)
# Q1916: exponents of integrated production int P dy ~ Us^3 * delta^(d-1)
for name,n,m,d in [('ML',0,1,1),('plane jet',-.5,1,1),('round jet',-1,1,2),('plane wake',-.5,.5,1),('round wake',-2/3,1/3,2)]:
  print(name,'int P ~ x^',3*n+m*(d-1)) if name!='ML' else print(name,'int P ~ x^0')
# Q1918
for s in (1,1/7,7): print('s',s,'2sqrt(s)/(1+s)',2*np.sqrt(s)/(1+s))
g=lambda r,s:(1-r)*(1+np.sqrt(s))/(1+r*np.sqrt(s))
for s in (1,7,1/7): print('r=0.5 s',s,g(.5,s),g(.5,s)/g(.5,1))
print('Mc: DU=2sqrt2 c ->Mc',2*np.sqrt(2)/2)
# Q1921/1924 constants from typical measured plane-wake values Us/U0=1.63 (x/th)^-1/2, b=0.29 (th x)^1/2
S=0.145/1.63; print('S',S,'nuT_hat',S/(2*np.log(2)),'doubling turnovers',np.log(2)/S)
I=np.sqrt(np.pi/np.log(2)); print('int f',I)
th=0.006;U0=10;nu=1.5e-5
Reth=U0*th/nu; Rew=Reth/I; print('Re_theta',Reth,'Re_w',Rew,'nuT/nu',S/(2*np.log(2))*Rew)
# Q1928: x/theta where Us/U0=0.01
print('x/theta',(1.63/0.01)**2, 'x(m)',(1.63/0.01)**2*th)
# Q1924 axisym Re_w ~x^-1/3 ; x factor to fall to 1/10
print('x factor',10**3)
# Q1929
CD={'cyl':1.2,'square':2.0}; print('plane Us ratio',np.sqrt(CD['square']/CD['cyl']))
print('axisym Us ratio disk/sphere',((1.17)/(0.4))**(1/3))
print('theta/D cyl',0.6,'square',1.0)
