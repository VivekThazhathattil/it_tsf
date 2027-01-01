import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
rho,U,c=1.2,30.,0.5;yy=np.linspace(-0.2,0.2,4001)
# self-similar far wake: deficit Wd(x)=W1*sqrt(c/x), width s(x)=s1*sqrt(x/c); theta fixed by deficit*width
W1,s1=0.12*U,0.008  # at x=c
def prof(x):
    W=W1*np.sqrt(c/x);s=s1*np.sqrt(x/c);return U-W*np.exp(-yy**2/(2*s**2))
for xc in (1,2,4):
    u=prof(xc*c);th=np.trapezoid(u/U*(1-u/U),yy);thl=np.trapezoid((U-u)/U,yy)
    print(xc,'umin',u.min(),'theta',th,'linear',thl,'Cd',2*th/c,'D per m',rho*U**2*th)
print('Gaussian exact int',np.sqrt(2*np.pi)*s1*0.12,)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
for xc,cc,ls in [(1,'k','-'),(2,'r','--'),(4,'b','-.')]: ax[0].plot(prof(xc*c)/U,yy*1e3,c=cc,ls=ls,label='$x/c=%d$'%xc)
ax[0].set_xlabel('$u/U$');ax[0].set_ylabel('$y$ (mm)');ax[0].set_xlim(0.85,1.02);ax[0].set_ylim(-100,100);ax[0].legend(fontsize=7)
xs=np.linspace(0.5,5,40)*c;thx=[np.trapezoid(prof(x)/U*(1-prof(x)/U),yy) for x in xs]
ax[1].plot(xs/c,np.array(thx)*1e3,'k-',label=r'$\theta$ (exact integrand)');ax[1].plot(xs/c,[np.trapezoid((U-prof(x))/U,yy)*1e3 for x in xs],'r--',label=r'$\int(1-u/U)\mathrm{d}y$ (linearised)')
ax[1].set_xlabel('$x/c$');ax[1].set_ylabel('thickness (mm)');ax[1].legend(fontsize=7);ax[1].set_ylim(0,3)
fig.tight_layout()
fs.save(fig,'ch26_more3_wake',params=dict(U=U,c=c))
