"""Inviscid Rayleigh growth rate for three smooth mixing-layer profiles with equal velocity jump 2 and equal vorticity thickness 1."""
import numpy as np, scipy.linalg as sl, matplotlib.pyplot as plt, figstyle as fs
from scipy.special import erf
def cheb(N):
    x=np.cos(np.pi*np.arange(N+1)/N); c=np.hstack([2,np.ones(N-1),2])*(-1)**np.arange(N+1)
    X=np.tile(x,(N+1,1)).T; dX=X-X.T; D=np.outer(c,1/c)/(dX+np.eye(N+1)); D-=np.diag(D.sum(1)); return D,x
L=30.; N=300; kap=3.; D,t=cheb(N); y=L*np.sinh(kap*t)/np.sinh(kap); dy=L*kap*np.cosh(kap*t)/np.sinh(kap); D=D/dy[:,None]; D2=D@D
a=0.5; b=1/np.sqrt(np.pi); cc=1/np.pi  # delta_omega=2a=sqrt(pi)b=pi*cc=1 with Delta U=2
P={'tanh':(lambda y:np.tanh(y/a),lambda y:-2/a**2*np.tanh(y/a)/np.cosh(y/a)**2),
   'erf':(lambda y:erf(y/b),lambda y:-2*(y/b)*2/np.sqrt(np.pi)/b**2*np.exp(-(y/b)**2)),
   'atan':(lambda y:2/np.pi*np.arctan(y/cc),lambda y:-2/np.pi*2*cc*y/(cc**2+y**2)**2)}
def maxgrowth(U,Upp,al):
    Ui=U(y)[1:-1]; Ui2=Upp(y)[1:-1]; B=(D2-al**2*np.eye(N+1))[1:-1,1:-1]; A=np.diag(Ui)@B-np.diag(Ui2)
    w=np.linalg.eigvals(np.linalg.solve(B,A)); i=np.argmax(w.imag); return al*w[i].imag,w[i].real
if __name__=='__main__':
    for k,(U,Up) in P.items(): print(k,'DeltaU',U(1e3)-U(-1e3),'max slope',np.max(np.gradient(U(y),y)),'center spacing',np.diff(y)[N//2])
    als=np.arange(0.1,1.45,0.05); res={}
    for k,(U,Up) in P.items(): res[k]=np.array([maxgrowth(U,Up,al)[0] for al in als]); i=res[k].argmax(); print(k,'peak omega_i*delta_w/DeltaU=',res[k][i]/2,'at alpha*delta_w=',als[i])
    fig,ax=plt.subplots(1,2,figsize=(9.4,3.4)); yy=np.linspace(-4,4,300)
    for (k,(U,Up)),c,ls in zip(P.items(),'krb',('-','--','-.')): ax[0].plot(yy,U(yy)/2,c+ls,label=k); ax[1].plot(als,res[k]/2,c+ls,label=k)
    ax[0].set_xlabel(r'$y/\delta_\omega$'); ax[0].set_ylabel(r'$U/\Delta U$ (shifted to $\pm1/2$)'); ax[0].legend(loc='upper left')
    ax[1].set_xlabel(r'$\alpha\delta_\omega$'); ax[1].set_ylabel(r'$\omega_i\,\delta_\omega/\Delta U$'); ax[1].legend(loc='lower right')
    ax[0].text(.85,.1,'(a)',transform=ax[0].transAxes); ax[1].text(.03,.9,'(b)',transform=ax[1].transAxes)
    fig.tight_layout(); fs.save(fig,'ch27_more4_profile',params=dict(L=L,N=N,kappa=kap))
