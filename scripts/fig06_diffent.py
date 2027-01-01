from figstyle import *
from scipy.stats import norm
fig,ax=plt.subplots(figsize=(5.2,3.2))
x=np.linspace(-3.2,3.2,2001);a=np.sqrt(3);b=1/np.sqrt(2)
hu=np.log2(2*a);hl=np.log2(2*np.e*b);hg=0.5*np.log2(2*np.pi*np.e)
ax.plot(x,np.where(abs(x)<a,1/(2*a),0),'b--',label=rf'uniform, $h={hu:.3f}$ bits')
ax.plot(x,np.exp(-abs(x)/b)/(2*b),'g-.',label=rf'Laplace, $h={hl:.3f}$ bits')
ax.plot(x,norm.pdf(x),'r-',label=rf'Gaussian, $h={hg:.3f}$ bits')
ax.set_xlim(-3,3);ax.set_ylim(0,0.8);ax.set_xlabel('$x/\\sigma$');ax.set_ylabel('$\\sigma f_X(x)$');ax.legend(loc='upper right')
save(fig,'ch06_maxent',params=dict(var=1))
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
for s,c,l in [(1.0,'r','-'),(0.25,'k','--')]:
    D=2.0**-np.arange(-1,9,0.5);H=[]
    for d in D:
        k=np.arange(-int(12*s/d)-1,int(12*s/d)+2);p=np.diff(norm.cdf(np.append(k,k[-1]+1)*d,scale=s));p=p[p>0];H.append(-(p*np.log2(p)).sum())
    ax[0].plot(np.log2(1/D),H,color=c,ls=l,marker='o',ms=3,mfc=c,label=rf'$\sigma={s}$')
    ax[0].plot(np.log2(1/D),np.log2(1/D)+0.5*np.log2(2*np.pi*np.e*s*s),color=c,ls=':',lw=0.8)
ax[0].set_xlabel(r'$\log_2(1/\Delta)$');ax[0].set_ylabel(r'$H(X_\Delta)$ [bits]');ax[0].set_xlim(-1,8);ax[0].set_ylim(-1,10);ax[0].legend(loc='upper left')
rng=np.random.default_rng(1);t=np.linspace(0,2*np.pi,200)
for rho,c,m in [(0,'k','o'),(0.9,'r','s')]:
    K=np.array([[1,rho],[rho,1]]);L=np.linalg.cholesky(K);z=L@rng.standard_normal((2,300))
    ax[1].plot(z[0],z[1]+(0 if rho==0 else 0),m,ms=2,color=c,alpha=0.35 if rho else 0.5,mfc=c)
    e=L@np.array([np.cos(t),np.sin(t)])*2;ax[1].plot(e[0],e[1],color=c,lw=1.5,label=rf'$\rho={rho}$')
ax[1].set_aspect('equal');ax[1].set_xlim(-4,4);ax[1].set_ylim(-4,4);ax[1].set_xlabel('$U$');ax[1].set_ylabel('$V$');ax[1].legend(loc='lower right')
fig.subplots_adjust(wspace=0.32);save(fig,'ch06_quant_ellipse',params=dict(seed=1))
fig,ax=plt.subplots(figsize=(5.2,3.2));rho=np.linspace(0,0.999,500)
ax.plot(rho,-0.5*np.log2(1-rho**2),'r-',label=r'$I(U;V)=-\frac{1}{2}\log_2(1-\rho^2)$');ax.plot(rho,np.log2(2*np.pi*np.e)+0.5*np.log2(1-rho**2),'k--',label=r'$h(U,V)$ for unit variances')
ax.plot([0.45],[-0.5*np.log2(1-0.45**2)],'ko',mfc='k');ax.annotate(r'$\rho_{uv}\approx0.45$ (wall layer)',(0.45,0.16),(0.05,1.0),arrowprops=dict(arrowstyle='->'),fontsize=9)
ax.set_xlim(0,1);ax.set_ylim(-1,5);ax.set_xlabel(r'correlation coefficient $\rho$');ax.set_ylabel('bits');ax.legend(loc='center left',bbox_to_anchor=(0,0.62))
save(fig,'ch06_mi_rho')
