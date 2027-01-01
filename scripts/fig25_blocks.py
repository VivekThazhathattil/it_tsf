import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
x=np.linspace(-2,2,400); X,Y=np.meshgrid(x,x); Z=X+1j*Y; R=np.abs(Z); T=np.angle(Z)
fig,ax=plt.subplots(1,4,figsize=(11,2.9))
def sp(a,u,v,title):
    a.streamplot(X,Y,u,v,color='b',linewidth=0.6,density=1.3,arrowsize=0.6); a.set_aspect('equal'); a.set_xlim(-2,2); a.set_ylim(-2,2); a.set_xlabel('$x$'); a.text(0,1.75,title,ha='center',fontsize=9,bbox=dict(fc='w',ec='none',pad=1))
m=1.0
sp(ax[0],m*X/(2*np.pi*R**2),m*Y/(2*np.pi*R**2),'source')
G=1.0
sp(ax[1],-G*Y/(2*np.pi*R**2),G*X/(2*np.pi*R**2),'vortex')
mu=1.0   # doublet w=-mu/(2 pi z) : u-iv = mu/(2 pi z^2)
f=-mu/(2*np.pi*Z**2); sp(ax[2],f.real,-f.imag,'doublet')
U=1.0; m=2*np.pi*1.0   # half body
f=U+m/(2*np.pi*Z); u=f.real; v=-f.imag
sp(ax[3],u,v,'source + uniform stream')
ax[3].contour(X,Y,U*Y+m/(2*np.pi)*T,levels=[m/2],colors='r',linewidths=1.2)
ax[3].plot(0,0,'ro',ms=3)
ax[0].set_ylabel('$y$')
fs.save(fig,'ch25_blocks',params=dict(m=m,U=U))
print('half-body half width at infinity', m/(2*U),' nose at x=',-m/(2*np.pi*U))
