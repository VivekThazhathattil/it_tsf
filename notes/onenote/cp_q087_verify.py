import numpy as np
from scipy.integrate import quad
rng=np.random.default_rng(1)
# Q1764 scales
u,L,nu=1.0,0.1,1.5e-5; eps=u**3/L
eta=(nu**3/eps)**.25; ueta=(nu*eps)**.25; tau=(nu/eps)**.5
print("Q1764 eps",eps,"eta",eta,"u_eta",ueta,"tau",tau,"L/eta",L/eta,"ReL",u*L/nu,"ReL^.75",(u*L/nu)**.75)
print(" nu(u/L)^2/eps",nu*(u/L)**2/eps,"1/ReL",nu/(u*L)," nu(ueta/eta)^2/eps",nu*(ueta/eta)**2/eps)
for l in (L,L/10,L/100,eta):
    ul=(eps*l)**(1/3); print("  l",l,"Re_l",ul*l/nu,"nu(ul/l)^2/eps",nu*(ul/l)**2/eps)
# Q1773 inertial range extent: EI=L/6, DI=60 eta, L/eta=ReL^(3/4)
for ReL in (1e3,2.56e3,1e4,1e5,1e6,1e8):
    print("Q1773 ReL",ReL,"L/eta",ReL**.75,"range ratio (L/6)/(60eta)",ReL**.75/360,"Re_lambda",np.sqrt(20/3*ReL))
# Q1767 integral scale from exp correlation and spectrum
Lx=0.3; up2=2.0
E11=lambda k:(2/np.pi)*up2*Lx/(1+(k*Lx)**2)
print("Q1767 int E11",quad(E11,0,np.inf)[0],"u'^2",up2,"L from E11(0)",np.pi*E11(0)/(2*up2),"L int f",quad(lambda r:np.exp(-r/Lx),0,np.inf)[0])
Rr=lambda r:quad(E11,0,np.inf,weight='cos',wvar=r)[0]
print(" R(0.2)/u'^2",Rr(0.2)/up2,"exp(-0.2/L)",np.exp(-0.2/Lx))
# Q1778 mixture flatness
g,s1,s2=0.1,3.0,0.5; x=np.where(rng.random(4_000_000)<g,s1,s2)*rng.standard_normal(4_000_000)
F=lambda x:np.mean((x-x.mean())**4)/np.var(x)**2
print("Q1778 Gaussian F",F(rng.standard_normal(4_000_000)),"S",np.mean(x**3)/np.var(x)**1.5,"mix F sample",F(x),"theory",3*(g*s1**4+(1-g)*s2**4)/(g*s1**2+(1-g)*s2**2)**2)
# Q1784 cumulants
from scipy import stats
print("Q1784 expon kappa:",[stats.expon.stats(moments='mvsk')],"kappa4 =mu4-3mu2^2 ->",9-3)
y=rng.exponential(size=(200000,16)).sum(1); print(" skew of sum of 16 exp",stats.skew(y),"theory",2/4,"excess kurt",stats.kurtosis(y),"theory",6/16)
# Q1782 sampling uncertainty of flatness
for N in (10**3,10**4,10**5):
    Fg=[F(rng.standard_normal(N)) for _ in range(400)]
    Fi=[F(np.sqrt(np.exp(1.0*rng.standard_normal(N)))*rng.standard_normal(N)) for _ in range(400)]
    print("Q1782 N",N,"Gauss F mean/std",np.mean(Fg),np.std(Fg),"theory std",np.sqrt(24/N),"| lognormal-mix F mean/std/median",np.mean(Fi),np.std(Fi),np.median(Fi))
print(" true flatness of sqrt(LN(0,1))*N: 3*E[e^{2z}]/E[e^{z}]^2... =3*exp(2)/exp(1)=",3*np.exp(1))
# Q1775 She-Leveque
zp=lambda p:p/9+2*(1-(2/3)**(p/3))
print("Q1775 SL zeta:",{p:round(zp(p),3) for p in (2,3,4,6,8)},"p/3:",{p:round(p/3,3) for p in (2,3,4,6,8)})
# Q1774 DNS cost
for Re in (1e3,1e4,1e5): print("Q1774 Re",Re,"points Re^(9/4)",Re**2.25,"cost Re^3",Re**3)
# Q1768 isotropic inversion E(k)=(k/pi) int r sin(kr) R_ii(r) dr, R_ii/2=int E sinc(kr)dk
Etest=lambda k:k**4*np.exp(-k**2)
Rii=lambda r:2*quad(lambda k:Etest(k)*np.sinc(k*r/np.pi),0,30)[0]
for k0 in (0.8,1.5):
    val=(k0/np.pi)*quad(lambda r:r*np.sin(k0*r)*Rii(r),0,40,limit=400)[0]
    print("Q1768 E(k0) inverse",val,"exact",Etest(k0))
