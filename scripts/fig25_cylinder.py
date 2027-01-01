import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
U=1.0; a=1.0
x=np.linspace(-3.2,3.2,500); y=np.linspace(-2.4,2.4,400); X,Y=np.meshgrid(x,y); Z=X+1j*Y
fig,ax=plt.subplots(1,3,figsize=(10,2.9))
for k,g in enumerate([0,0.5,1.0]):          # g = Gamma/(4 pi U a), clockwise positive
    G=g*4*np.pi*U*a
    # w = U(z+a^2/z) + i G/(2 pi) ln z  (clockwise circulation G>0)
    psi=U*(Y-a**2*Y/(X**2+Y**2))+G/(2*np.pi)*np.log(np.hypot(X,Y))
    psi=np.ma.masked_where(np.hypot(X,Y)<a,psi)
    ax[k].contour(X,Y,psi,levels=np.linspace(-3,3,31)+ (0.0),colors='b',linewidths=0.6,linestyles='solid')
    ax[k].contour(X,Y,psi,levels=[G/(2*np.pi)*np.log(a)],colors='r',linewidths=1.2)
    t=np.linspace(0,2*np.pi,200); ax[k].fill(a*np.cos(t),a*np.sin(t),color='0.85',ec='k')
    c0=np.sqrt(1-g**2)
    for sx in ([-1,1] if g<1 else [1]): ax[k].plot(sx*a*c0,-a*g,'ko',ms=4)
    ax[k].set_aspect('equal'); ax[k].set_xlabel('$x/a$'); ax[k].set_xlim(-3.2,3.2); ax[k].set_ylim(-2.4,2.4)
    ax[k].text(0,2.0,r'$\Gamma/(4\pi Ua)=%.1f$'%g,ha='center',fontsize=9,bbox=dict(fc='w',ec='none',pad=1))
ax[0].set_ylabel('$y/a$'); 
fs.save(fig,'ch25_cylinder',params=dict(U=U,a=a))
# Cp
th=np.linspace(0,2*np.pi,400)
fig,ax=plt.subplots(figsize=(5,3.3))
for i,g in enumerate([0,0.5,1.0]):
    ut=-2*U*np.sin(th)-g*2*U     # surface speed magnitude sign: u_theta = -2U sin(theta) - Gamma/(2 pi a)
    ax.plot(np.degrees(th),1-ut**2/U**2,color='krb'[i],ls=fs.LS[i],label=r'$\Gamma/(4\pi Ua)=%.1f$'%g)
ax.invert_yaxis(); ax.set_xlabel(r'$\theta$ (deg, from rear stagnation point $\theta=0$... see caption)'.replace(r' (deg, from rear stagnation point $\theta=0$... see caption)',' (deg)')); ax.set_ylabel('$C_p$'); ax.set_xlim(0,360); ax.set_xticks(range(0,361,60)); ax.legend(fontsize=8)
fs.save(fig,'ch25_cylinder_cp',params=dict(U=U))
