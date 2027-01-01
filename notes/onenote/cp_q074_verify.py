import numpy as np
from scipy.integrate import quad
# potential cylinder drag, lift with circulation (gamma = Gamma/(2 pi a U))
th=np.linspace(0,2*np.pi,200001)
for g in [0,0.5,1.0]:
    ut=-2*np.sin(th)+g*2   # u_theta/U with Gamma/(2 pi a)=2 g U  -> Gamma=4 pi a U g
    cp=1-ut**2
    D=-np.trapz(cp*np.cos(th),th)/2; L=-np.trapz(cp*np.sin(th),th)/2
    print(g,'Cd',round(D,6),'Cl',round(L,6),'KJ 2*Gamma/(U*2a)=',4*np.pi*g*2/ (2*np.pi)/1*1)
# KJ: L'=rho U Gamma, Cl=L'/(0.5 rho U^2 2a)=Gamma/(U a)=4 pi g ; check sign magnitude
print('Cl expected',4*np.pi*0.5)
# Magnus estimate a=0.1 m, U=10, Omega=100, rho=1.2
a,U,Om,rho=0.1,10.,100.,1.2
G=2*np.pi*a**2*Om; print('Gamma',G,'L',rho*U*G,'spin ratio',Om*a/U,'Cl',G/(U*a))
# crude separated model: potential Cp up to theta_s, then constant base Cp_b, symmetric
for ths,cb in [(80,-1.1),(120,-0.4)]:
    t=np.radians(ths)
    f=quad(lambda x:(1-4*np.sin(x)**2)*np.cos(x),0,t)[0]+cb*(np.sin(np.pi)-np.sin(t))
    # Cd = -1/2 * int_0^{2pi} Cp cos = -int_0^pi Cp cos
    print(ths,cb,'Cd_p',-f)
# Blasius flat plate (one side, laminar) Cf=1.328/sqrt(Re_L), two sides
for Re in [1e5,1e6]: print(Re,1.328/np.sqrt(Re),2*1.328/np.sqrt(Re))
