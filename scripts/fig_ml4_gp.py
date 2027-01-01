import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, numpy as np, matplotlib.pyplot as plt
rng=np.random.default_rng(0)
def rbf(a,b,l,s=1.0): return s**2*np.exp(-0.5*(a[:,None]-b[None])**2/l**2)
x=np.array([-2.5,-1.5,-0.5,0.3,1.2,2.2]);y=np.sin(x)+0.1*rng.normal(size=6);sn=0.1;xs=np.linspace(-4,8,400)
fig,axs=plt.subplots(1,3,figsize=(7.4,2.6),sharey=True)
for ax,l in zip(axs,[0.2,1.0,3.0]):
    K=rbf(x,x,l)+sn**2*np.eye(6);Ks=rbf(xs,x,l);mu=Ks@np.linalg.solve(K,y);v=1-np.einsum('ij,ji->i',Ks,np.linalg.solve(K,Ks.T));sd=np.sqrt(np.maximum(v,0))
    lml=-0.5*y@np.linalg.solve(K,y)-0.5*np.linalg.slogdet(K)[1]-3*np.log(2*np.pi)
    ax.fill_between(xs,mu-2*sd,mu+2*sd,color='c',alpha=0.3,lw=0);ax.plot(xs,mu,'b-');ax.plot(xs,np.sin(xs),'k--',lw=1);ax.plot(x,y,'ro',ms=4)
    ax.set_xlabel('$x$');ax.text(0.04,0.9,f'$\\ell={l}$, $\\log p(y)={lml:.1f}$',transform=ax.transAxes,fontsize=8);ax.set_ylim(-2.5,2.8)
axs[0].set_ylabel('$f(x)$');fig.tight_layout();fs.save(fig,'ch33_ml_gp',params={'ell':[0.2,1,3],'noise':sn})
