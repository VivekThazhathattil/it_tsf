from figstyle import *
G=2*np.pi; rc=0.5; S0=6.0   # Lamb-Oseen circulation, core radius, background shear du/dy=-S0 (same sign vorticity)
x=np.linspace(-2,2,401); X,Y=np.meshgrid(x,x,indexing='ij'); R2=X**2+Y**2+1e-30
f=(1-np.exp(-R2/rc**2))/R2*G/(2*np.pi)   # u_theta/r
# clockwise vortex: u=+f*y, v=-f*x ; background u=-S0*y... make both give same-sign vorticity
u=f*Y-S0*Y*0 - S0*Y*0; v=-f*X
u=u-(-S0)*0
# vorticity of clockwise vortex is negative; background u=S0*y has omega=-S0 (negative): same sign
u=u+S0*Y
dx=x[1]-x[0]; ux,uy=np.gradient(u,dx,dx); vx,vy=np.gradient(v,dx,dx)
w=vx-uy; Sxx,Syy,Sxy=ux,vy,0.5*(uy+vx); Sn=Sxx**2+Syy**2+2*Sxy**2; Q=0.5*(0.5*w**2-Sn)
print('omega at core',w[200,200],'far',w[5,200],'max |w|',abs(w).max(),'Q max',Q.max(),'Q at core',Q[200,200], 'Q far',Q[5,200])
fig,ax=plt.subplots(1,3,figsize=(7.4,2.5))
c=ax[0].contourf(X,Y,-w,levels=np.linspace(0,18,19),cmap='gray_r'); ax[0].contour(X,Y,-w,levels=[0.5*(-w).max()],colors='r',linestyles='--')
ax[0].set_xlabel(r'$x$ (m)'); ax[0].set_ylabel(r'$y$ (m)'); fig.colorbar(c,ax=ax[0],label=r'$-\omega_z$ (1/s)',ticks=[0,6,12,18])
c=ax[1].contourf(X,Y,Q,levels=np.linspace(-2,max(Q.max(),2)*1.0,17),cmap='gray_r'); ax[1].contour(X,Y,Q,levels=[0],colors='r',linestyles='--')
ax[1].set_xlabel(r'$x$ (m)'); ax[1].set_ylabel(r'$y$ (m)'); fig.colorbar(c,ax=ax[1],label=r'$Q$ (1/s$^2$)')
ax[2].plot(x,-w[200],'k',label=r'$-\omega_z$'); ax[2].plot(x,Q[200],'r--',label=r'$Q$'); ax[2].axhline(0,color='0.6',lw=0.6); ax[2].set_xlabel(r'$y$ (m) at $x=0$'); ax[2].set_ylabel('value (1/s or 1/s$^2$)'); ax[2].legend(loc='upper right',fontsize=8)
for a in ax[:2]: a.set_aspect('equal')
fig.tight_layout(); save(fig,'ch25_more_qcrit',params=dict(Gamma=G,rc=rc,S0=S0))
