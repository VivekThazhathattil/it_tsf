import numpy as np, matplotlib.pyplot as plt, figstyle as fs
b=8/3
# (1) two Rayleigh-Benard rolls from the Lorenz modes, a^2=1/2, r=2
fig,ax=plt.subplots(figsize=(6.2,3.4))
a=np.sqrt(0.5); r=2.0; X=np.sqrt(b*(r-1)); Y=X; Z=r-1
x=np.linspace(0,2*np.pi/a,400); z=np.linspace(0,np.pi,200); XX,ZZ=np.meshgrid(x,z)
Tn=1-ZZ/np.pi+(np.sqrt(2)/(np.pi*r))*(Y*np.cos(a*XX)*np.sin(ZZ)-Z*np.sin(2*ZZ)/np.sqrt(2))
cf=ax.contourf(XX/np.pi,ZZ/np.pi,Tn,levels=np.linspace(0,1,11),cmap='gray_r',alpha=0.55)
xg=np.linspace(0,2*np.pi/a,200); zg=np.linspace(0,np.pi,100); Xg,Zg=np.meshgrid(xg,zg)
ax.streamplot(xg/np.pi,zg/np.pi,-X*np.sin(a*Xg)*np.cos(Zg),X*a*np.cos(a*Xg)*np.sin(Zg),color='r',density=0.9,linewidth=0.7,arrowsize=1.0)
ax.set_ylim(0,1); ax.set_xlabel(r'$x/H$'); ax.set_ylabel(r'$z/H$'); fig.colorbar(cf,ax=ax,label=r'$T/\Delta T$ (dark: hot)',pad=0.02)
fig.tight_layout(); fs.save(fig,'ch27_note_nb1_rolls',source_data=['analytic Galerkin modes of the Lorenz truncation'],params=dict(a2=0.5,b=b,r=r))
# (2) real part of the complex eigenvalues at C+- against r for several Prandtl numbers
fig,ax=plt.subplots(figsize=(5.2,3.4)); r_=np.linspace(1.02,28,400)
for sg,c,l in zip([10,7,2],'kbr',['-','--','-.']):
    re=[]
    for rr in r_:
        c0=np.sqrt(b*(rr-1)); J=np.array([[-sg,sg,0],[1,-1,-c0],[c0,c0,-b]]); re.append(np.linalg.eigvals(J).real.max())
    ax.plot(r_,re,c=c,ls=l,label=r'$\sigma=%g$'%sg)
ax.axhline(0,c='0.5',lw=0.6); ax.set_xlabel(r'$r=\mathrm{Ra}/\mathrm{Ra}_c$'); ax.set_ylabel(r'largest $\mathrm{Re}\,\lambda$ at $C_\pm$'); ax.legend(); ax.set_ylim(-1.6,0.6)
fig.tight_layout(); fs.save(fig,'ch27_note_nb1_hopf',source_data=['numpy eigenvalues of the Lorenz Jacobian at C+-'],params=dict(b=b))
