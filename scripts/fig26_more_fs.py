from figstyle import *
from scipy.integrate import solve_bvp, solve_ivp
def fs(beta,emax=14):
    def f(e,y): return np.vstack([y[1],y[2],-y[0]*y[2]-beta*(1-y[1]**2)])
    bc=lambda a,b:np.array([a[0],a[1],b[1]-1])
    e=np.linspace(0,emax,800); y0=np.vstack([e-1,np.minimum(e/3,1),np.exp(-e)*0.5])
    s=solve_bvp(f,bc,e,y0,tol=1e-9,max_nodes=100000); assert s.success; return s
res={}
for b in [1.0,0.5,0.0,-0.1,-0.19]:
    s=fs(b); e=np.linspace(0,12,2000); y=s.sol(e); res[b]=(e,y); 
    i99=np.argmax(y[1]>=0.99); dstar=np.trapezoid(1-y[1],e); th=np.trapezoid(y[1]*(1-y[1]),e)
    print('beta',b,"f''(0)",y[2][0],"f'''(0)",s.sol(0,1)[2] if False else -b,'eta99',e[i99],'delta*',dstar,'theta',th,'H',dstar/th)
b=0.0; s=fs(0.0); e=np.linspace(0,12,2000); y=s.sol(e); print('blasius-form check',y[2][0]/np.sqrt(2))
# Hiemenz delta99, momentum thickness etc for m=1: eta=y sqrt(a/nu)
fig,ax=plt.subplots(1,2,figsize=(6.8,2.9))
for (b,(e,y)),ls,c in zip(res.items(),LS,'krbcm'): ax[0].plot(y[2],e,color=c,ls=ls,label=rf'$\beta={b:.3g}$'); ax[1].plot(y[1],e,color=c,ls=ls)
ax[0].set_xlabel(r"$f''(\eta)\ \propto\ $ vorticity $|\omega|$"); ax[0].set_ylabel(r'$\eta$'); ax[0].set_ylim(0,6); ax[0].legend(fontsize=8,loc='upper right')
ax[1].set_xlabel(r"$f'(\eta)=u/U_e$"); ax[1].set_ylabel(r'$\eta$'); ax[1].set_ylim(0,6)
fig.tight_layout(); save(fig,'ch26_more_fs',params=dict(betas=list(res.keys()),method='solve_bvp tol 1e-9'))
