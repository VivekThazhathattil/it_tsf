from figstyle import *
N=32; L=2*np.pi; x=np.arange(N)*L/N; X,Y=np.meshgrid(x,x,indexing='ij'); rng=np.random.default_rng(3)
k=np.fft.fftfreq(N,1/N); KX,KY=np.meshgrid(k,k,indexing='ij'); K2=KX**2+KY**2; K2[0,0]=1
def smooth(): 
    a=np.fft.fft2(rng.standard_normal((N,N)))*np.exp(-K2/8); a[0,0]=0; return np.real(np.fft.ifft2(a))
us,vs=smooth(),smooth(); us/=us.std(); vs/=vs.std()
uh,vh=np.fft.fft2(us),np.fft.fft2(vs)
div_h=1j*KX*uh+1j*KY*vh; phi_h=-div_h/K2*(-1)   # solve lap(phi)=div => phi_h=-div_h/K2
phi_h=-div_h/K2; phi_h[0,0]=0
gx=np.real(np.fft.ifft2(1j*KX*phi_h)); gy=np.real(np.fft.ifft2(1j*KY*phi_h))
up,vp=us-gx,vs-gy
dv=lambda u,v:np.real(np.fft.ifft2(1j*KX*np.fft.fft2(u)+1j*KY*np.fft.fft2(v)))
d0,d1=np.abs(dv(us,vs)).max(),np.abs(dv(up,vp)).max()
ke=lambda u,v:0.5*np.mean(u**2+v**2)
print('max div before',d0,'after',d1,'KE',ke(us,vs),ke(up,vp),ke(gx,gy),'orth',np.mean(up*gx+vp*gy))
fig,ax=plt.subplots(1,3,figsize=(7.2,2.6))
for a,(u,v,c,lab) in zip(ax,[(us,vs,'k',r'(a) $\mathbf{u}^*$'),(gx,gy,'r',r'(b) $\nabla\phi$'),(up,vp,'b',r'(c) $\mathbf{u}=\mathbf{u}^*-\nabla\phi$')]):
    a.quiver(X,Y,u,v,color=c,scale=60,width=0.004); a.set_xlabel(r'$x$'); a.set_ylabel(r'$y$'); a.set_aspect('equal'); a.set_title(lab,fontsize=9)
fig.tight_layout(); save(fig,'ch24_more_projection',params=dict(N=N,seed=3,divmax_before=d0,divmax_after=d1,KE=[ke(us,vs),ke(up,vp),ke(gx,gy)]))
