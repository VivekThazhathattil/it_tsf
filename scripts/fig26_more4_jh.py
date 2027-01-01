import numpy as np, figstyle as fs
from scipy.integrate import solve_bvp
import matplotlib.pyplot as plt
# converging channel, u_r=-(|Q|/(2 alpha r)) psi(s), s=theta/alpha, int_{-1}^{1} psi ds=2
# psi'''+4a^2 psi' = Rea psi psi'  ->  psi''+4a^2 psi = (Rea/2) psi^2 + C
s=np.linspace(0,1,401)
def solve(al,Rea,guess=None):
    def f(x,y,p):return np.vstack([y[1],-4*al**2*y[0]+0.5*Rea*y[0]**2+p[0],y[0]])
    bc=lambda ya,yb,p:np.array([ya[1],yb[0],ya[2],yb[2]-1.0,])[[0,1,2,3]]
    y0=np.vstack([1.5*(1-s**2),-3*s,1.5*(s-s**3/3)])
    r=solve_bvp(f,lambda ya,yb,p:np.array([ya[1],yb[0],ya[2],yb[2]-1.0]),s,y0,p=[-3.0],tol=1e-9,max_nodes=100000)
    assert r.success;return r
def stokes(al):return 2*(np.cos(2*al*s)-np.cos(2*al))/ (np.sin(2*al)/al-2*np.cos(2*al))
for al in (0.05,0.1,0.3,0.5,1.0):
    r=solve(al,0.0);print('alpha',al,'psi(0) BVP',r.sol(0)[0],'closed form',stokes(al)[0],'lubrication 1.5','err % ',100*(r.sol(0)[0]/1.5-1))
for Rea in (0,1,5,20,100):
    r=solve(0.1,Rea);print('alpha 0.1 Rea',Rea,'psi(0)',r.sol(0)[0],'wall shear psi\'(1)',r.sol(1)[1])
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
for Rea,c,ls in [(0,'k','-'),(5,'r','--'),(20,'b','-.'),(100,'c',':')]:
    r=solve(0.1,Rea);ax[0].plot(r.sol(s)[0],s,c=c,ls=ls,label=r'$\mathrm{Re}_\alpha=%g$'%Rea)
ax[0].plot(1.5*(1-s**2),s,'g-',lw=0.6,label='lubrication');ax[0].set_xlabel(r'$\psi(s)$');ax[0].set_ylabel(r'$s=\theta/\alpha$');ax[0].legend(fontsize=7,loc='lower left')
Rs=np.logspace(-1,2,13)
for al,c,ls in [(0.1,'k','-'),(0.5,'r','--')]:
    ax[1].semilogx(Rs,[solve(al,R).sol(0)[0] for R in Rs],c=c,ls=ls,label=r'$\alpha=%g$'%al)
ax[1].axhline(1.5,c='g',lw=0.6);ax[1].set_xlabel(r'$\mathrm{Re}_\alpha=\alpha|Q|/\nu$');ax[1].set_ylabel(r'centreline $\psi(0)$');ax[1].legend(fontsize=7)
fig.tight_layout();fs.save(fig,'ch26_more4_jh')
