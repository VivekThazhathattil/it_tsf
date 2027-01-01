from figstyle import *
from scipy.integrate import solve_bvp
def f(z,y): F,Fp,G,Gp,H=y; return np.vstack([Fp,F**2-G**2+Fp*H,Gp,2*F*G+Gp*H,-2*F])
bc=lambda a,b:np.array([a[0],a[2]-1,a[4],b[0],b[2]])
z=np.linspace(0,14,600); y0=np.zeros((5,z.size)); y0[2]=np.exp(-z); y0[0]=0.3*z*np.exp(-z); y0[1]=0.3*(1-z)*np.exp(-z); y0[3]=-np.exp(-z); y0[4]=-0.88*(1-np.exp(-z))
s=solve_bvp(f,bc,z,y0,tol=1e-9,max_nodes=100000); print(s.success)
zz=np.linspace(0,10,1000); Y=s.sol(zz); print("F'(0)",s.sol(0)[1],"G'(0)",s.sol(0)[3],"H(inf)",s.sol(14)[4]); i=np.argmax(Y[2]<0.01); print('delta99-ish (G=0.01)',zz[i]); print('z for G=0.5',zz[np.argmax(Y[2]<0.5)])
print('torque coeff one face: M/(rho sqrt(nu) Omega^1.5 R^4)=',np.pi/2*(-s.sol(0)[3]))
fig,ax=plt.subplots(1,2,figsize=(6.6,2.8))
ax[0].plot(Y[0],zz,'k',label=r'$F$ (radial $u/r\Omega$)'); ax[0].plot(Y[2],zz,'r--',label=r'$G$ (azimuthal $v/r\Omega$)'); ax[0].set_xlabel('$F$, $G$'); ax[0].set_ylabel(r'$\zeta=z\sqrt{\Omega/\nu}$'); ax[0].legend(fontsize=8,loc='upper right'); ax[0].set_ylim(0,8)
ax[1].plot(Y[4],zz,'b-.'); ax[1].set_xlabel(r'$H=w/\sqrt{\nu\Omega}$'); ax[1].set_ylabel(r'$\zeta=z\sqrt{\Omega/\nu}$'); ax[1].set_ylim(0,8); ax[1].axvline(Y[4][-1],color='0.6',ls=':')
fig.tight_layout(); save(fig,'ch26_more_disk',params=dict(method='solve_bvp tol 1e-9'))
