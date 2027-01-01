import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
U=2.;a=0.5/np.pi;m=2*np.pi*a*U   # full far width = m/U = 2 pi a = 1 m
print('a',a,'m',m,'width',m/U)
th=np.linspace(1e-3,np.pi-1e-3,600);r=a*(np.pi-th)/np.sin(th)
x=r*np.cos(th)+0*r;y=r*np.sin(th)
q2=U**2*(1+2*a*np.cos(th)/r+a**2/r**2);cp=1-q2/U**2
i=np.argmin(cp);print('Cpmin',cp[i],'at x',x[i],'y',y[i],'x/a',x[i]/a,'umax',np.sqrt(q2[i]),'nose x',x[-1],'width at x=0',2*a*np.pi/2/1,'th90 y',a*np.pi/2)
print('p drop kPa at min',-cp[i]*0.5*1000*U**2/1e3)
X,Y=np.meshgrid(np.linspace(-1,2,300),np.linspace(-1.2,1.2,240));R2=X**2+Y**2
u=U+m/(2*np.pi)*X/R2;v=m/(2*np.pi)*Y/R2
fig,ax=plt.subplots(1,2,figsize=(7.6,3.2))
ax[0].streamplot(X,Y,u,v,color='b',density=1.1,linewidth=0.6,arrowsize=0.6)
ax[0].plot(x,y,'k-');ax[0].plot(x,-y,'k-');ax[0].plot([0],[0],'ro');ax[0].plot([-a],[0],'ks',ms=4)
ax[0].set_xlabel('$x$ (m)');ax[0].set_ylabel('$y$ (m)');ax[0].set_xlim(-1,2);ax[0].set_ylim(-1.2,1.2);ax[0].set_aspect('equal')
ax[1].plot(x,cp,'k-');ax[1].set_xlim(-0.2,1.5);ax[1].set_xlabel('$x$ (m) along the surface');ax[1].set_ylabel('$C_p$');ax[1].axhline(0,c='gray',lw=0.5)
fig.tight_layout()
fs.save(fig,'ch25_more3_halfbody',params=dict(U=U,a=a))
