from figstyle import *
from scipy.integrate import solve_bvp
EM=8; et=np.linspace(0,EM,300)
def fs(beta,guess=None):
    f=lambda t,y:np.vstack([y[1],y[2],-y[0]*y[2]-beta*(1-y[1]**2)])
    bc=lambda ya,yb:np.array([ya[0],ya[1],yb[1]-1])
    t=np.linspace(0,EM,200); y0=guess if guess is not None else np.vstack([t-1+np.exp(-t),1-np.exp(-t),np.exp(-t)])
    s=solve_bvp(f,bc,t,y0,tol=1e-8,max_nodes=20000); return s
fig,ax=plt.subplots(1,2,figsize=(8.2,3.2)); out=[]
for beta,c,ls in [(1.0,'b','-.'),(0.3,'c',':'),(0.0,'r','-'),(-0.1,'m','--'),(-0.19,'k',(0,(5,1,1,1,1,1)))]:
    s=fs(beta); a=s.sol(0)[2]; out.append((beta,a)); ax[0].plot(s.sol(et)[1],et,c=c,ls=ls,label=r'$\beta=%.4g$, $f^{\prime\prime}(0)=%.3f$'%(beta,a))
ax[0].set_xlabel(r'$u/U_e=f^{\prime}(\eta)$'); ax[0].set_ylabel(r'$\eta\propto y/\delta$'); ax[0].set_xlim(0,1.05); ax[0].set_ylim(0,6); ax[0].legend(fontsize=7.5,loc='upper left')
bs=np.linspace(0,1.5,16); fw=[fs(b).sol(0)[2] for b in bs]; bn=np.linspace(0,-0.19,10); fn=[fs(b).sol(0)[2] for b in bn]
ax[1].plot(np.r_[bn[::-1],bs],np.r_[fn[::-1],fw],'r-'); ax[1].axhline(0,c='k',lw=.5); ax[1].axvline(-0.19884,c='k',ls=':',lw=.8); ax[1].set_xlabel(r'$\beta=2m/(m+1)$'); ax[1].set_ylabel(r'$f^{\prime\prime}(0)\propto\tau_w$'); ax[1].set_xlim(-0.25,1.5); ax[1].set_ylim(0,1.4)
print(out)
fig.tight_layout(); save(fig,'ch12_falkner_skan',params=dict(betas=[1,.3,0,-.1,-.19]))
