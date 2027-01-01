"""Ellingsen-Palm (1975) Eq. 8: u-deviation u-U(z) carried by the closed cellular flow psi=A sin(pi y) sin(pi z) on U=z (S=1); backward particle tracing."""
import numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, datetime
A=0.2; k=np.pi; ts=[1.5,6,20]; n=100
y,z=np.meshgrid(np.linspace(0,1,n),np.linspace(0,1,n))
def vel(y,z): return A*k*np.sin(k*y)*np.cos(k*z), -A*k*np.cos(k*y)*np.sin(k*z)
def back(t,m=1200):
  Y,Z=y.copy(),z.copy(); h=-t/m
  for _ in range(m):
    a=vel(Y,Z); b=vel(Y+h/2*a[0],Z+h/2*a[1]); c=vel(Y+h/2*b[0],Z+h/2*b[1]); d=vel(Y+h*c[0],Z+h*c[1])
    Y=Y+h/6*(a[0]+2*b[0]+2*c[0]+d[0]); Z=Z+h/6*(a[1]+2*b[1]+2*c[1]+d[1])
  return Z
plt.rcParams.update({'font.size':9,'font.family':'serif','mathtext.fontset':'cm'})
fig,ax=plt.subplots(1,3,figsize=(7.2,2.6),sharey=True)
for a,t in zip(ax,ts):
  du=back(t)-z
  im=a.contourf(y,z,du,levels=np.linspace(-1,1,21),cmap='RdBu_r',extend='both')
  a.contour(y,z,np.sin(k*y)*np.sin(k*z),levels=6,colors='k',linewidths=0.4)
  a.set_xlabel('$y$'); a.text(0.04,0.92,f'$t={t:g}$',transform=a.transAxes); a.set_aspect('equal')
ax[0].set_ylabel('$z$'); cb=fig.colorbar(im,ax=ax,shrink=0.85,pad=0.02,ticks=[-1,0,1]); cb.set_label('$(u-U)/ (S L)$')
fig.savefig('figures/ch43_p034_cells.pdf',bbox_inches='tight',metadata={'Title':'script scripts/fig_ch43_p034_cells.py; A=0.2,k1=k2=pi,S=1,t=1.5,6,20; created '+datetime.datetime.now().isoformat()})
print(np.abs(du).max())
