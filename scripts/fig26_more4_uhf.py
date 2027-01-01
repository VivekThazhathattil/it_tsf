import numpy as np, figstyle as fs
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import matplotlib.pyplot as plt
E=np.linspace(0,60,6001)
def blas(s):return solve_ivp(lambda t,y:[y[1],y[2],-0.5*y[0]*y[2]],[0,60],[0,0,s],t_eval=E,rtol=1e-11,atol=1e-13,dense_output=True)
s0=brentq(lambda s:blas(s).y[1,-1]-1,0.3,0.36,xtol=1e-14);B=blas(s0)
def fF(e):return B.sol(e)
def uwt(Pr,L=60):
    # theta''+Pr/2 f theta'=0, theta(0)=1, theta(inf)=0 : linear -> theta'(0) by quadrature
    I=solve_ivp(lambda t,y:[y[0]*(-0.5*Pr*fF(t)[0])],[0,L],[1.0],rtol=1e-11,atol=1e-14,dense_output=True)  # y=theta'
    th0=lambda c:1.0 if False else None
    # theta' = c*exp(-Pr/2 int f); theta(inf)=0 => 1 = -c * int exp(-Pr/2 int f) 
    z=solve_ivp(lambda t,y:[np.exp(y[1]) ,-0.5*Pr*fF(t)[0]],[0,L],[0,0],rtol=1e-11,atol=1e-14)
    # y0=int exp(-Pr/2 F1)... recompute properly below
    return None
def Fint(Pr,L=60):
    z=solve_ivp(lambda t,y:[-0.5*Pr*fF(t)[0]],[0,L],[0.0],t_eval=E[E<=L],rtol=1e-11,atol=1e-14);return z.t,np.exp(z.y[0])
def nusselt_uwt(Pr):
    t,g=Fint(Pr);I=np.trapezoid(g,t);return 1/I   # -theta'(0)
def uhf(Pr):
    # g''+Pr/2 (f g'-f' g)=0, g'(0)=-1, g(inf)=0 : linear; solve two IVPs  g=a*g1+b*g2
    def rhs(t,y):
        f,fp,_=fF(t);return [y[1],-0.5*Pr*(f*y[1]-fp*y[0])]
    L=40
    s1=solve_ivp(rhs,[0,L],[1,0],t_eval=E[E<=L],rtol=1e-11,atol=1e-14);s2=solve_ivp(rhs,[0,L],[0,1],t_eval=E[E<=L],rtol=1e-11,atol=1e-14)
    # need bounded solution: choose g(0)=g0 s.t. g(L)=0 with g'(0)=-1 -> g0*s1(L)+(-1)*s2(L)=0
    g0=s2.y[0,-1]/s1.y[0,-1];g=g0*s1.y[0]-s2.y[0];return s1.t,g,g0
print('f"0',s0)
for Pr in (0.71,1,7,100):
    nu0=nusselt_uwt(Pr);t,g,g0=uhf(Pr);print('Pr',Pr,'UWT coeff',nu0,'/Pr^1/3',nu0/Pr**(1/3),'UHF coeff 1/g(0)',1/g0,'/Pr^1/3',1/g0/Pr**(1/3),'ratio',1/g0/nu0)
Prs=np.logspace(-1,2,13);u1=[nusselt_uwt(p) for p in Prs];u2=[1/uhf(p)[2] for p in Prs]
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
for Pr,c,ls in [(0.71,'k','-'),(7,'r','--')]:
    t,g,g0=uhf(Pr);tt,gg=Fint(Pr);I=np.cumsum(gg)*(tt[1]-tt[0]);th=1-I/I[-1]
    ax[0].plot(th,tt,c=c,ls=ls);ax[0].plot(g/g0,t,c=c,ls=ls,lw=0.6)
ax[0].set_ylim(0,10);ax[0].set_xlabel(r'$(T-T_\infty)/(T_w-T_\infty)$');ax[0].set_ylabel(r'$\eta=y\sqrt{U/\nu x}$')
ax[0].plot([],[],'k-',label=r'$\mathrm{Pr}=0.71$');ax[0].plot([],[],'r--',label=r'$\mathrm{Pr}=7$');ax[0].legend(fontsize=7)
ax[1].loglog(Prs,np.array(u1),'k-',label='isothermal wall');ax[1].loglog(Prs,np.array(u2),'r--',label='uniform heat flux')
ax[1].loglog(Prs,0.332*Prs**(1/3),'k:',lw=0.7);ax[1].loglog(Prs,0.453*Prs**(1/3),'r:',lw=0.7)
ax[1].set_xlabel(r'$\mathrm{Pr}$');ax[1].set_ylabel(r'$\mathrm{Nu}_x\,\mathrm{Re}_x^{-1/2}$');ax[1].legend(fontsize=7)
fig.tight_layout();fs.save(fig,'ch26_more4_uhf')
