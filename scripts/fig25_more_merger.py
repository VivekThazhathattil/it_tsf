from figstyle import *
N=128; L=2*np.pi; x=np.arange(N)*L/N; X,Y=np.meshgrid(x,x,indexing='ij'); k=np.fft.fftfreq(N,1/N); KX,KY=np.meshgrid(k,k,indexing='ij'); K2=KX**2+KY**2; K2i=1/np.where(K2==0,1,K2); K2i[0,0]=0
mask=(abs(KX)<N/3)&(abs(KY)<N/3); nu=1e-3; a=0.4; d=1.2; w0=10.0
def gauss(x0,y0): 
    dx=(X-x0+np.pi)%L-np.pi; dy=(Y-y0+np.pi)%L-np.pi; return w0*np.exp(-(dx**2+dy**2)/a**2)
w=gauss(np.pi-d/2,np.pi)+gauss(np.pi+d/2,np.pi); wh=np.fft.fft2(w)
def rhs(wh):
    ph=wh*K2i; u=np.real(np.fft.ifft2(1j*KY*ph)); v=np.real(np.fft.ifft2(-1j*KX*ph))   # psi: lap psi=-w -> psi_h=w_h/K2 ; u=psi_y, v=-psi_x
    wx=np.real(np.fft.ifft2(1j*KX*wh)); wy=np.real(np.fft.ifft2(1j*KY*wh))
    return -np.fft.fft2(u*wx+v*wy)*mask-nu*K2*wh
dt=0.01; snaps={0:None,3:None,5:None,8:None}; nst=int(8/dt+0.5); I0=np.sum(w)*(L/N)**2
for n in range(nst+1):
    t=n*dt
    for s in snaps:
        if abs(t-s)<dt/2: snaps[s]=np.real(np.fft.ifft2(wh)).copy()
    k1=rhs(wh);k2=rhs(wh+dt/2*k1);k3=rhs(wh+dt/2*k2);k4=rhs(wh+dt*k3); wh=wh+dt/6*(k1+2*k2+2*k3+k4)
wf=np.real(np.fft.ifft2(wh)); print('circulation',I0,np.sum(wf)*(L/N)**2,'max w',[s.max() for s in snaps.values()],'d/a',d/a)
fig,ax=plt.subplots(1,4,figsize=(7.4,2.1))
for a_,(t,s) in zip(ax,snaps.items()):
    a_.contourf(X,Y,s,levels=np.linspace(0,10,11),cmap='gray_r'); a_.set_xlim(1.5,4.8); a_.set_ylim(1.5,4.8); a_.set_aspect('equal'); a_.set_xlabel(r'$x$ (m)'); a_.set_title(rf'$t={t}$ s',fontsize=9)
ax[0].set_ylabel(r'$y$ (m)'); fig.tight_layout(); save(fig,'ch25_more_merger',params=dict(N=N,nu=nu,a=a,d=d,omega0=w0,dt=dt,scheme='pseudo-spectral RK4, 2/3 dealiasing'))
