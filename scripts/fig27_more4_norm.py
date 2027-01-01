"""Transient growth depends on the norm: 2x2 lift-up model v'=-a v, eta'=-b eta + c v; Euclid vs Lyapunov norm vs weight."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy.linalg import expm, solve_continuous_lyapunov as lyap, sqrtm
a,b,c=0.01,0.02,1.0; A=np.array([[-a,0],[c,-b]]); t=np.linspace(0,300,601)
def G(t,W=np.eye(2)):  # max over unit-W-norm initial data of the W-norm squared at time t
    Wh=np.real(sqrtm(W)); Wi=np.linalg.inv(Wh); return np.array([np.linalg.norm(Wh@expm(A*s)@Wi,2)**2 for s in t])
if __name__=='__main__':
    P=lyap(A.T,-np.eye(2)); kP=np.linalg.cond(P)  # A^T P+P A=-I
    G0=G(t); GP=G(t,P); i=G0.argmax()
    print('P=',P,'cond',kP,'sqrt(cond)',np.sqrt(kP)); print('Gmax Euclid',G0.max(),'at t',t[i],'analytic (c/(b-a))^2*(1/4)^2 =',(c/(b-a)*.25)**2,'sqrt cond bound on G:',kP)
    print('Gmax P-norm',GP.max(),'at t',t[GP.argmax()])
    ws=np.logspace(-4,4,161); Gm=np.array([G(np.linspace(0,300,301),np.diag([1,w])).max() for w in ws])
    print('Gmax at w=1e-4,1,1e4',Gm[0],Gm[80],Gm[-1]); print('w for G=1:',ws[Gm<1.0001][:1])
    fig,ax=plt.subplots(1,2,figsize=(9.4,3.4))
    ax[0].semilogy(t,G0,'k-',label=r'Euclidean norm $|v|^2+|\eta|^2$'); ax[0].semilogy(t,GP,'r--',label=r'Lyapunov norm $\mathbf{x}^T P\mathbf{x}$'); ax[0].axhline(kP,color='b',ls='-.',lw=1,label=r'$\kappa(P)$ bound')
    ax[0].set_xlabel(r'time $t$'); ax[0].set_ylabel(r'$G(t)=\max\,\|\mathbf{x}(t)\|^2/\|\mathbf{x}(0)\|^2$'); ax[0].set_ylim(1e-5,3e4); ax[0].legend(fontsize=8,loc='lower left')
    ax[1].loglog(ws,Gm,'k-'); ax[1].set_xlabel(r'weight $w$ of $\eta$ in the norm $|v|^2+w|\eta|^2$'); ax[1].set_ylabel(r'$G_{\max}$'); ax[1].axvline(1,color='grey',lw=.6,ls=':')
    ax[0].text(.03,.9,'(a)',transform=ax[0].transAxes); ax[1].text(.03,.9,'(b)',transform=ax[1].transAxes)
    fig.tight_layout(); fs.save(fig,'ch27_more4_norm',params=dict(a=a,b=b,c=c))
