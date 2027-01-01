"""Dispersion relations of seven wave types; phase and group speeds for stated parameters."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
g=9.81; gam=0.072; rho=1000.; Om=7.292e-5; a=6.371e6; phi=np.radians(45.); beta=2*Om*np.cos(phi)/a; f45=2*Om*np.sin(phi)
c_s=np.sqrt(1.4*287*288.); H=10.; N=0.01; th=np.radians(45.); B=0.1; rho_hg=13534.; mu0=4e-7*np.pi; vA=B/np.sqrt(mu0*rho_hg)
W={ 'sound in air (288 K)':lambda k:c_s*k,
    'gravity-capillary, deep water':lambda k:np.sqrt(g*k+gam/rho*k**3),
    'shallow-water gravity, $H=10$ m':lambda k:np.sqrt(g*H)*k,
    'internal gravity, $N=0.01$ s$^{-1}$, $\\theta=45^\\circ$':lambda k:N*np.cos(th)*np.ones_like(k),
    'inertial, 45$^\\circ$N, $\\theta=45^\\circ$':lambda k:2*Om*np.cos(th)*np.ones_like(k),
    'Rossby, 45$^\\circ$N ($|\\omega|=\\beta/k$)':lambda k:beta/k,
    "Alfv\'en, mercury, $B=0.1$ T":lambda k:vA*k}
if __name__=='__main__':
    print('beta',beta,'f45',f45,'c_s',c_s,'sqrt(gH)',np.sqrt(g*H),'vA',vA,'N cos',N*np.cos(th),'2Om cos',2*Om*np.cos(th))
    for lam,nm in ((0.1,'gravity-capillary deep'),(0.017,'gravity-capillary deep'),(100,'gravity-capillary deep'),(1000,'shallow'),(100,'sound'),(1000,'Rossby'),(4e6,'Rossby'),(100,'Alfv')):
        k=np.array([2*np.pi/lam]); key=[s for s in W if nm.split()[0] in s][0]; w=W[key](k)[0]; dk=1e-6*k[0]; cg=(W[key](k+dk)[0]-W[key](k-dk)[0])/(2*dk)
        if 'Rossby' in nm: print(nm,'lam',lam,'omega',w,'cp',-w/k[0],'cg',beta/k[0]**2) 
        else: print(nm,'lam',lam,'omega',w,'cp',w/k[0],'cg',cg,'period',2*np.pi/w)
    k0=2*np.pi/100; print('internal lam=100: omega',N*np.cos(th),'cp',N*np.cos(th)/k0,'|cg|',N*np.sin(th)/k0,'period min',2*np.pi/(N*np.cos(th))/60); print('inertial lam=100: cp',2*Om*np.cos(th)/k0,'period h',2*np.pi/(2*Om*np.cos(th))/3600); print('Alfven lam=100 omega',vA*k0)
    print('capillary minimum phase speed analytic (4 g gam/rho)^(1/4)',(4*g*gam/rho)**0.25,'at lambda',2*np.pi*np.sqrt(gam/(rho*g)))
    lam=np.logspace(-3,7.5,800); k=2*np.pi/lam; fig,ax=plt.subplots(1,2,figsize=(10,4.4))
    st=['k-','r--','b-.','c:','m-','g--','k:']; 
    for (nm,fn),s in zip(W.items(),st):
        m=(lam>1e5) if 'Rossby' in nm else np.ones_like(lam,bool)
        w=fn(k)[m]; ax[0].loglog(lam[m],w,s,color=s[0] if s[0]!='k' or '-' in s else 'k',label=nm); ax[1].loglog(lam[m],w/k[m],s,label=nm)
    for A in ax: A.set_xlabel(r'wavelength $\lambda=2\pi/k$ (m)')
    ax[0].set_ylabel(r'frequency $\omega$ (s$^{-1}$)'); ax[1].set_ylabel(r'phase speed $|\omega|/k$ (m/s)'); ax[1].set_ylim(1e-3,1e5); ax[0].set_ylim(1e-6,1e6)
    h,l=ax[0].get_legend_handles_labels(); fig.legend(h,l,loc='lower center',ncol=3,fontsize=8,bbox_to_anchor=(0.5,-0.02)); ax[0].text(.03,.08,'(a)',transform=ax[0].transAxes); ax[1].text(.03,.08,'(b)',transform=ax[1].transAxes)
    fig.tight_layout(rect=(0,0.17,1,1)); fs.save(fig,'ch28_more4_waves',params=dict(H=H,N=N,B=B,rho_hg=rho_hg,gam=gam,lat=45))
