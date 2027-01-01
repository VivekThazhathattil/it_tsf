import numpy as np
from scipy.integrate import quad
w=2.0;U0=1.7;U=3.0;T=2*np.pi/w
t=np.linspace(0,T,200001)[:-1];u=U0*np.cos(w*t)+U
print('mean',u.mean(),'std',u.std(),U0/np.sqrt(2),'rms',np.sqrt((u**2).mean()),np.sqrt(U**2+U0**2/2))
# P696
tau=np.linspace(0,5,11);R=[np.mean(np.cos(w*t)*np.cos(w*(t+a))) for a in tau];print(np.allclose(R,0.5*np.cos(w*tau)))
# P697
for ph in [0,np.pi/4,np.pi/2]:
    print(ph,np.mean(np.cos(w*t)*np.cos(w*t+ph)),0.5*np.cos(ph))
# P698
rho=1.204;cp=1005;print('heat flux',rho*cp*0.5*1*0.1)
# P699
m=10;c=4186;P=m*c*1/3600;eps=P/m;nu=1.0e-6;print('P',P,'eps',eps,'eta',(nu**3/eps)**.25)
# P700
R=0.1;tau0=R/2*8;ust=np.sqrt(tau0/1000);print(tau0,ust,5e-6/ust,10.7e-6/ust,1.004e-6*5/ust)
# P701
for k in [0.40,0.41,0.42]:print(k,10.7-np.log(10.7)/k)
print('k for 5.0',np.log(10.7)/(10.7-5))
