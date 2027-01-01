import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
k=0.41;B=5.0
print("log extents 3sqrt(Re)..0.15Re")
for Re in [180,550,1000,5200,2e4,1e5]:
    lo,hi=3*np.sqrt(Re),0.15*Re;print(Re,round(lo,1),round(hi,1),round(hi/lo,2),round(np.log10(hi/lo),2) if hi>lo else None)
print("Re for ratio 10:",(10/0.05)**2,"ratio1:",(1/0.05)**2)
print("source 30..0.1Re: Re>300 ; decade Re>3000")
# Coles
W=lambda e:2*np.sin(np.pi*e/2)**2
for Pi in [0.0,0.4,0.55]:
    D=quad(lambda e:-np.log(e)/k+Pi/k*(2-W(e)),0,1)[0];print("Pi",Pi,"int F",D,(1+Pi)/k,"edge lift",2*Pi/k)
Pi=0.55
for Cf in [0.002,0.003,0.004]:
    ut=np.sqrt(Cf/2);print("Cf",Cf,"ut/U",ut,"delta*/delta",(1+Pi)/k*ut)
# friction law at Re_tau
for Re in [1000,5000]:
    Ue=np.log(Re)/k+B+2*Pi/k;print("Retau",Re,"Ue+",Ue,"Cf",2/Ue**2)
# Cf average
for ReL in [1e5,1e6,1e7]:
    print("ReL",ReL,"lam",1.328/np.sqrt(ReL),"turb",0.074*ReL**-0.2,"pipe fanning(0.079)",0.079*ReL**-0.25,"darcy",0.316*ReL**-0.25, "lamD",64/ReL)
print("avg factor",1/(1-0.2),"lam 2")
# duct
rho=1.2;nu=1.5e-5;D=0.2;L=50;U=10
Re=U*D/nu;f=0.316*Re**-0.25;dp=f*L/D*rho*U**2/2;Q=np.pi*D**2/4*U;print("duct",Re,f,f/4,dp,Q,Q*dp,"tau_w",f/8*rho*U**2,"ut",np.sqrt(f/8)*U)
# Spalding
def Up(yp):return brentq(lambda u:u+np.exp(-k*B)*(np.exp(k*u)-1-k*u-(k*u)**2/2-(k*u)**3/6)-yp,0,40)
for yp in [1,3,5,10]:
    u=Up(yp);print("y+",yp,"U+",u,"tau err (U/y)",u/yp-1 ,"actual ratio y+/U+",yp/u)
# position error
for d in [5e-6]:
    print("pos err frac",d/(1.5e-5/0.5))
# rough
yp=300;dU=5.0
U0=np.log(yp)/k+B-dU;print("true U+",U0)
# measured U = U0*ut0; y fixed => y+ = yp*(ut/ut0). smooth law fit: U/ut=ln(y ut/nu)/k+B
f_=lambda r:U0/r-(np.log(yp*r)/k+B)   # r=ut/ut0
r=brentq(f_,0.3,3);print("ut ratio",r,"Cf ratio",r**2)
for dU in [2,5]:
    U0=np.log(yp)/k+B-dU;r=brentq(lambda r:U0/r-(np.log(yp*r)/k+B),0.3,3);print(dU,r)
# collapse sensitivity
print("3% ut err => U/ut change at U/ut=25:",0.03*25)
# wall model: first point 
for yp in [30,100,300]:
    print(yp,"U+",np.log(yp)/k+B)
