"""Restricted Euler dynamics of the velocity-gradient tensor in the Q-R plane (ch29)."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
def rhs(t,y):
    A=y.reshape(3,3); A2=A@A; return (-A2+np.trace(A2)/3*np.eye(3)).ravel()
def blow(t,y): return np.linalg.norm(y)-1e5
blow.terminal=True
rng=np.random.default_rng(5); fig,ax=plt.subplots(1,2,figsize=(9.6,3.6)); tb=[]
Rg=np.linspace(-0.35,0.35,400); ax[0].plot(Rg,-(27/4*Rg**2)**(1/3),'0.3',lw=1.0)
for n in range(14):
    A=rng.standard_normal((3,3)); A-=np.trace(A)/3*np.eye(3); A/=np.linalg.norm(A)
    s=solve_ivp(rhs,[0,50],A.ravel(),events=blow,rtol=1e-10,atol=1e-12,dense_output=True,method='DOP853'); tb.append(s.t[-1])
    ts=np.linspace(0,s.t[-1]*0.999999,3000); Y=s.sol(ts).reshape(3,3,-1); Y=np.moveaxis(Y,2,0)
    nm=np.linalg.norm(Y,axis=(1,2)); Q=-0.5*np.einsum('nij,nji->n',Y,Y)/nm**2; R=-np.einsum('nij,njk,nki->n',Y,Y,Y)/3/nm**3
    ax[0].plot(R,Q,color='krbcmg'[n%6],lw=.8); ax[0].plot(R[0],Q[0],'o',ms=3,color='krbcmg'[n%6])
    if n<3: ax[1].semilogy(ts,nm,color='krbcmg'[n],ls=fs.LS[n])
    print(n,'t_blow',round(s.t[-1],3),'final (R,Q) norm',round(R[-1],3),round(Q[-1],3))
ax[0].set_xlabel(r'$R/\|A\|^3$');ax[0].set_ylabel(r'$Q/\|A\|^2$');ax[0].set_xlim(-0.35,0.35);ax[0].set_ylim(-0.6,0.4);ax[0].text(.03,.05,'(a)',transform=ax[0].transAxes)
ax[0].text(-0.33,-0.52,r'$27R^2/4+Q^3=0$',fontsize=8);ax[1].set_xlabel('$t$');ax[1].set_ylabel(r'$\|A\|$ (Frobenius norm)');ax[1].text(.03,.9,'(b)',transform=ax[1].transAxes)
fs.save(fig,'ch29_restricted_euler',params=dict(n_traj=14,seed=5,tol=1e-10))
print('mean blowup time',np.mean(tb),'min',min(tb),'max',max(tb))
