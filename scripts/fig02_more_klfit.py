from figstyle import *
from scipy.stats import norm
from scipy.optimize import minimize
x=np.linspace(-9,9,18001); dx=x[1]-x[0]
p=0.5*norm.pdf(x,-2,0.7)+0.5*norm.pdf(x,2,0.7)
def D(a,b):
    m=a>1e-300; return (a[m]*np.log(a[m]/np.maximum(b[m],1e-300))).sum()*dx
mu_f=0.0; s_f=np.sqrt(4+0.49); qf=norm.pdf(x,mu_f,s_f)
f=lambda th: D(norm.pdf(x,th[0],np.exp(th[1])),p)
r=minimize(f,[1.5,np.log(1.0)],method='Nelder-Mead',options=dict(xatol=1e-6,fatol=1e-10)); mu_r,s_r=r.x[0],np.exp(r.x[1]); qr=norm.pdf(x,mu_r,s_r)
print('forward fit',mu_f,s_f,'D(p||q)',D(p,qf),'D(q||p)',D(qf,p)); print('reverse fit',mu_r,s_r,'D(q||p)',D(qr,p),'D(p||q)',D(p,qr))
fig,ax=plt.subplots(figsize=(4.8,3.1))
ax.plot(x,p,'k',label=r'target $P$ (bimodal)'); ax.plot(x,qf,'r',ls=LS[1],label=r'fit minimising $D(P\|Q)$'); ax.plot(x,qr,'b',ls=LS[2],label=r'fit minimising $D(Q\|P)$')
ax.set_xlim(-6,6); ax.set_xlabel(r'$u/u_{\rm ref}$'); ax.set_ylabel('PDF'); ax.legend(fontsize=8,loc='upper center',bbox_to_anchor=(0.5,1.0))
ax.set_ylim(0,1.3); fig.tight_layout(); save(fig,'ch02_more_klfit')
