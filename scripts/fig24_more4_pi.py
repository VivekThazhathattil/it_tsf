import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
rho,mu,R=1000.,1e-3,5e-3;nu=mu/rho
def pis(Re,f):
    U=Re*nu/(2*R);G=f*rho*U**2/(2*R)/2   # Darcy: G=f*(1/D)*(rho U^2/2)
    G=f/(2*R)*0.5*rho*U**2;Q=np.pi*R**2*U
    return Q*mu/(G*R**4),rho*G*R**3/mu**2
Rl=np.linspace(50,2300,100);Rt=np.linspace(4000,1e5,200)
a=np.array([pis(r,64/r) for r in Rl]);b=np.array([pis(r,0.3164*r**-0.25) for r in Rt])
print('pi/8',np.pi/8,a[:,0].min(),a[:,0].max())
fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.loglog(a[:,1],a[:,0],'k-',label='laminar (Hagen--Poiseuille)');ax.loglog(b[:,1],b[:,0],'r--',label='turbulent (Blasius law)')
ax.set_xlabel(r'$\Pi_2=\rho GR^3/\mu^2$');ax.set_ylabel(r'$\Pi_1=Q\mu/(GR^4)$');ax.legend()
fig.tight_layout();fs.save(fig,'ch24_more4_pi',params=dict(R=R))
# worked example
G=32.;Ql=np.pi*G*R**4/(8*mu);print('Ql',Ql,'U',Ql/(np.pi*R**2),'Re',2*R*Ql/(np.pi*R**2)/nu)
from scipy.optimize import brentq
for GG in (3200.,32000.):
    Qlam=np.pi*GG*R**4/(8*mu)
    # turbulent Blasius: G = 0.3164/(2R) * Re^-1/4 *0.5 rho U^2, U=Re nu/(2R)
    fRe=lambda Re: 0.3164*Re**-0.25/(2*R)*0.5*rho*(Re*nu/(2*R))**2-GG
    Re=brentq(fRe,3000,1e6);Qt=np.pi*R**2*Re*nu/(2*R)
    print(GG,'Qlam',Qlam,'Re_lam',2*R*Qlam/(np.pi*R**2)/nu,'Re_blasius',Re,'Qt',Qt,Qt/Qlam)
