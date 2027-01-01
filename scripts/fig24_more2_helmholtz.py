import numpy as np, matplotlib.pyplot as plt, figstyle
n=64; x=np.linspace(0,2*np.pi,n,endpoint=False); X,Y=np.meshgrid(x,x,indexing='ij')
phi=0.5*np.sin(X)*np.cos(Y); psi=0.5*np.cos(X)*np.sin(2*Y)+0.3*np.sin(Y)
k=np.fft.fftfreq(n,1/n); KX,KY=np.meshgrid(k,k,indexing='ij')
d=lambda f,K: np.real(np.fft.ifft2(1j*K*np.fft.fft2(f)))
u_p=np.stack([d(phi,KX),d(phi,KY)]); u_s=np.stack([d(psi,KY),-d(psi,KX)]); u=u_p+u_s
uh=np.fft.fft2(u,axes=(1,2)); k2=KX**2+KY**2; k2[0,0]=1
kdotu=KX*uh[0]+KY*uh[1]; ip=np.stack([KX*kdotu/k2,KY*kdotu/k2]); ip[:,0,0]=0
up=np.real(np.fft.ifft2(ip,axes=(1,2))); us=u-up
err=max(abs(up-u_p).max(),abs(us-u_s).max()); print('recovery err',err)
div=lambda v: d(v[0],KX)+d(v[1],KY); curl=lambda v: d(v[1],KX)-d(v[0],KY)
print('div(us)',abs(div(us)).max(),'curl(up)',abs(curl(up)).max(),'int u_p.u_s',np.mean((up*us).sum(0)))
fig,ax=plt.subplots(1,3,figsize=(7.4,2.6),sharey=True); s=4
for a,v,t in zip(ax,[u,up,us],['$\\mathbf{u}$','$\\nabla\\phi$ (irrotational)','$\\nabla\\times(\\psi\\hat{\\mathbf{z}})$ (solenoidal)']):
    a.quiver(X[::s,::s],Y[::s,::s],v[0][::s,::s],v[1][::s,::s],color='k',scale=9,width=0.005)
    a.set_xlabel('$x$\n'+t,fontsize=9); a.set_aspect('equal')
    a.set_xticks([0,np.pi,2*np.pi]); a.set_xticklabels(['0','$\\pi$','$2\\pi$'])
ax[0].set_ylabel('$y$'); ax[0].set_yticks([0,np.pi,2*np.pi]); ax[0].set_yticklabels(['0','$\\pi$','$2\\pi$'])
figstyle.save(fig,'ch24_more2_helmholtz',params=dict(n=n,err=float(err)))
