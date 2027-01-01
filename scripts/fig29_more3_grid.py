"""Exam problem: scales, Re_lambda and energy flux of grid turbulence; Pao model spectrum E=C eps^(2/3) k^(-5/3) exp(-1.5 C (k eta)^(4/3)), C=1.5."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
U=10.; M=0.05; x=40*M; up=0.15; nn=1.3; nu=1.5e-5; C=1.5
eps=1.5*nn*up**2*U/x; eta=(nu**3/eps)**.25; lam=np.sqrt(15*nu*up**2/eps); L=up**3/eps; Rel=up*lam/nu; taue=np.sqrt(nu/eps); ue=(nu*eps)**.25
if __name__=='__main__':
    print('eps',eps,'eta mm',eta*1e3,'lam mm',lam*1e3,'L mm',L*1e3,'Re_lam',Rel,'ReL',up*L/nu,'tau_eta ms',taue*1e3,'u_eta',ue,'lam/eta',lam/eta,'L/eta',L/eta,'check Rel^2 ratio',(15)**.5*(up*L/nu)**.5)
    print('f at k eta=1 (Hz)',U/(2*np.pi*eta),'f at 1/L',U/(2*np.pi*L),'urms/U',up/U,'dt/dx at', 'E(k=1/L)',C*eps**(2/3)*(1/L)**(-5/3), 'time x/U s',x/U,'tau_L',L/up)
    a=1.5*C; k=np.logspace(1,4.3,400); E=C*eps**(2/3)*k**(-5/3)*np.exp(-a*(k*eta)**(4/3))
    from scipy.integrate import quad
    D=quad(lambda p:2*nu*p**2*C*eps**(2/3)*p**(-5/3)*np.exp(-a*(p*eta)**(4/3)),0,np.inf)[0]; print('dissipation integral',D,'eps',eps)
    fig,ax=plt.subplots(1,2,figsize=(8.8,3.4))
    ax[0].loglog(k,E,'k-',label='model spectrum'); ax[0].loglog(k,C*eps**(2/3)*k**(-5/3),'r--',label=r'$C\varepsilon^{2/3}k^{-5/3}$')
    for kk,l,c in ((1/L,r'$1/L$','b'),(1/lam,r'$1/\lambda$','c'),(1/eta,r'$1/\eta$','m')): ax[0].axvline(kk,color=c,ls=':'); ax[0].text(kk*1.06,0.03,l,color=c,fontsize=8,transform=ax[0].get_xaxis_transform())
    ax[0].set_ylim(1e-8,1e-3); ax[0].set_xlabel(r'wavenumber $k$ (m$^{-1}$)'); ax[0].set_ylabel(r'$E(k)$ (m$^3$/s$^2$)'); ax[0].legend(fontsize=8,loc='upper right')
    ke=np.logspace(-2,0.5,200); ax[1].plot(ke,np.exp(-a*ke**(4/3)),'k-',label=r'flux $\Pi(k)/\varepsilon$'); ax[1].plot(ke,1-np.exp(-a*ke**(4/3)),'r--',label=r'dissipated below $k$')
    for kk,l,c in ((eta/L,r'$k=1/L$','b'),(eta/lam,r'$k=1/\lambda$','c')): ax[1].axvline(kk,color=c,ls=':'); 
    ax[1].set_xscale('log'); ax[1].set_xlabel(r'$k\eta$'); ax[1].set_ylabel('fraction of $\\varepsilon$'); ax[1].legend(fontsize=8,loc='center left')
    print('Pi/eps at 1/lam',np.exp(-a*(eta/lam)**(4/3)),'at 1/L',np.exp(-a*(eta/L)**(4/3)),'k eta at Pi=0.5',(np.log(2)/a)**.75)
    fig.subplots_adjust(wspace=0.3); fs.save(fig,'ch29_more3_grid',params=dict(U=U,M=M,up=up,n=nn,nu=nu))
