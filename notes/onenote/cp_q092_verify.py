import numpy as np, sympy as sp
from scipy.integrate import quad
# Pope model spectrum (Pope 2000, Sec. 6.5), units eta=1, nu=1, eps=1
C=1.5; cL=6.78; p0=2; beta=5.2; ceta=0.40
def E(k,L):
    fL=(k*L/np.sqrt((k*L)**2+cL))**(5/3+p0)
    fe=np.exp(-beta*(((k)**4+ceta**4)**0.25-ceta))
    return C*k**(-5/3)*fL*fe
for L in [100,1000,10000]:
    kk=np.logspace(-4,1.5,6000)
    D=2*kk**2*E(kk,L); eps_int=np.trapz(D,kk)
    Ek=np.trapz(E(kk,L),kk)  # k-energy
    Lint=1.5*(Ek*2/3)**1.5  # L=k^{3/2}/eps with eps=1
    kpk=kk[np.argmax(D)]
    kE=kk[np.argmax(E(kk,L)*kk**(5/3))]
    # flux Pi(k)=eps-int_0^k D ; fraction of dissipation at k eta<0.1 and >0.1, 0.3
    cum=np.array([np.trapz(D[:i+1],kk[:i+1]) for i in range(0,len(kk),1)])
    f=lambda x: np.interp(x,kk,cum)/eps_int
    print(f"L/eta={L}: int D dk={eps_int:.3f}; D peak at k*eta={kpk:.3f}; Lint/eta(k^1.5/eps)={Lint:.0f}; dissipated below k eta=0.1: {f(0.1):.3f}, below 0.3: {f(0.3):.3f}, below 1: {f(1):.3f}")
    ks=np.array([0.01,0.1])
    print("   compensated E k^5/3/(C eps^2/3) at k=1e-2/eta,1e-1/eta:",E(ks,L)*ks**(5/3)/C)
# 4/5 law: (1/r^4) d(r^4 S3)/dr = -4 eps
r,eps=sp.symbols('r epsilon',positive=True); S3=-sp.Rational(4,5)*eps*r
print("4/5 check:",sp.simplify(sp.diff(r**4*S3,r)/r**4))
# skewness with K41 S2=C2 (eps r)^{2/3}, C2~2.0 (Pope: C2=2.0 from C=1.5)
C2=2.0; print("skewness S3/S2^1.5 =", -0.8/C2**1.5)
# lognormal K62 exponents mu=0.25
mu=0.25
z=lambda p:p/3-mu*p*(p-3)/18
print("zeta2,zeta6,zeta_p peak p*:",z(2),z(6),1.5+3/mu, z(1.5+3/mu))
# multifractal cutoff exponent -1/(1+h)
for h in [1/3,0.3,0.25,0.2,1/9]: print("h=%.3f exponent %.3f"%(h,1/(1+h)))
# one decade of inertial range: Re needed
print("Re factor per decade of L/eta:",10**(4/3))
# inertial range definition (Pope): l_EI=L/6, l_DI=60 eta
for Re in [1e3,1e4,1e5,1e6,1e7,1e8]:
    Lq=Re**0.75; print(f"Re_L={Re:.0e}: L/eta={Lq:.0f}, inertial width (L/6)/(60eta)={Lq/360:.2f}, decades={np.log10(max(Lq/360,1e-9)):.2f}, Re_lambda=sqrt(20 Re_L/3)={np.sqrt(20*Re/3):.0f}")
print("Re_L for width=1 decade:",3600**(4/3), " width 10 decades? ")
# Q1870 log layer
kap=0.41
for yp in [30,100,1000]:
    eta=(kap*yp)**0.25; LC=kap*yp; print(f"y+={yp}: eta+={eta:.2f}, L_C+={LC:.1f}, L_C/eta={LC/eta:.1f}")
# Q1872 numbers
nu=1.5e-5; u=1; L=0.1; eps_=u**3/L; eta=(nu**3/eps_)**0.25; print("eps",eps_,"eta mm",eta*1e3,"tau_eta ms",1e3*(nu/eps_)**0.5, "u_eta",(nu*eps_)**0.25)
print("wire 1 mm / eta",1e-3/eta, "freq U/eta kHz (U=10)", 10/eta/2/np.pi/1e3)
g=(eps_/(15*nu))**0.5; print("rms du/dx",g)
h=1e-3; sig=0.05; sg=sig/(np.sqrt(2)*h); print("noise grad",sg,"eps bias frac",15*nu*sg**2/eps_)
Nbox=3*1.5/0.005; print("N for eta=0.005 box 2pi, kmax eta=1.5, kmax=N/3:",Nbox)
for Rl in [100,400,1000]:
    ReL=3*Rl**2/20; print("Re_lambda",Rl,"Re_L",ReL,"L/eta",ReL**0.75)
