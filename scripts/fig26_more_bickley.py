from figstyle import *
import sympy as sp
x,y,nu,M=sp.symbols('x y nu M',positive=True)
umax=(3*M**2/(32*nu*x))**sp.Rational(1,3); beta=(M/(48*nu**2*x**2))**sp.Rational(1,3); eta=beta*y
psi=umax/beta*sp.tanh(eta); u=sp.diff(psi,y); v=-sp.diff(psi,x)
res=sp.simplify(u*sp.diff(u,x)+v*sp.diff(u,y)-nu*sp.diff(u,y,2)); print('PDE residual (symbolic):',res)
Mm=sp.integrate(sp.simplify((u**2).subs({M:2,nu:1,x:1})),(y,-sp.oo,sp.oo)); print('momentum flux check (M=2):',sp.N(Mm))
nu_,M_=1e-6,2e-5
for xx in [0.1,0.25,0.5]:
    um=(3*M_**2/(32*nu_*xx))**(1/3); b=(M_/(48*nu_**2*xx**2))**(1/3); print('x',xx,'umax',um,'b_half',np.arccosh(np.sqrt(2))/b,'Q',2*um/b,'Re_local',um*np.arccosh(np.sqrt(2))/b/nu_)
et=np.linspace(-4,4,400)
fig,ax=plt.subplots(1,2,figsize=(6.6,2.8))
ax[0].plot(1/np.cosh(et)**2,et,'k',label=r'$u/u_{\max}=\mathrm{sech}^2\eta$'); ax[0].plot(np.tanh(et),et,'r--',label=r'$\tanh\eta$ (stream function)'); ax[0].set_xlabel(r'$u/u_{\max}$, $\psi/\psi_\infty$'); ax[0].set_ylabel(r'$\eta=\beta(x)\,y$'); ax[0].legend(fontsize=7,loc='upper left')
xs=np.linspace(0.05,1,100); ax[1].loglog(xs,(3*M_**2/(32*nu_*xs))**(1/3)*100,'k',label=r'$u_{\max}\ (\mathrm{cm/s})\propto x^{-1/3}$'); ax[1].loglog(xs,np.arccosh(np.sqrt(2))/(M_/(48*nu_**2*xs**2))**(1/3)*1e3,'r--',label=r'$b_{1/2}\ (\mathrm{mm})\propto x^{2/3}$')
ax[1].loglog(xs,2*(3*M_**2/(32*nu_*xs))**(1/3)/(M_/(48*nu_**2*xs**2))**(1/3)*1e4,'b:',label=r'$Q\ (10^{-4}\,\mathrm{m^2/s})\propto x^{1/3}$')
ax[1].set_xlabel(r'$x$ (m)'); ax[1].set_ylim(0.5,ax[1].get_ylim()[1]); ax[1].legend(fontsize=8,loc='lower left'); ax[1].set_ylabel('value in the unit shown')
fig.tight_layout(); save(fig,'ch26_more_bickley',params=dict(nu=nu_,M=M_))
