from figstyle import *
import sympy as sp
x=np.linspace(0,2*np.pi,2000)
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9),gridspec_kw=dict(width_ratios=[1.3,1]))
p=np.cos(10*x)*np.cos(12*x)
ax[0].plot(x,p,color='0.65',lw=0.9,label=r'$\cos10x\,\cos12x$');ax[0].plot(x,0.5*np.cos(2*x),'r-',label=r'$\frac{1}{2}\cos 2x$ (difference)')
ax[0].plot(x,0.5*np.cos(2*x)+0*x,'r-');ax[0].set_xlabel(r'$x$');ax[0].set_ylabel('product');ax[0].set_xlim(0,2*np.pi);ax[0].set_ylim(-1.35,1.8);ax[0].legend(fontsize=8,loc='upper right',ncol=1)
for k,h,c in [(10,1,'k'),(12,1,'k'),(2,.5,'r'),(22,.5,'b')]: ax[1].vlines(k,0,h,color=c,lw=2.2)
for k,h,c in [(20,1,'k'),(26,1,'k'),(6,.5,'r'),(46,.5,'b')]: ax[1].vlines(k,0,h,color=c,lw=2.2,alpha=0.0)
ax[1].axvline(16,color='gray',ls=':');ax[1].text(16.6,1.12,r'$\kappa_c$',color='gray')
ax[1].set_xlim(0,26);ax[1].set_ylim(0,1.3);ax[1].set_xlabel(r'$\kappa$');ax[1].set_ylabel('amplitude')
ax[1].annotate('',xy=(22,0.62),xytext=(11,1.03),arrowprops=dict(arrowstyle='->',color='b'));ax[1].annotate('',xy=(2,0.62),xytext=(11,1.03),arrowprops=dict(arrowstyle='->',color='r'))
fig.tight_layout();save(fig,'ch14_beat',params=dict(k1=10,k2=12,kc=16))
# wall behaviour
y=np.logspace(-1,2.3,300);A=25.0
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].loglog(y,1-np.exp(-y/A),'k-',label=r'Van Driest $f_d$ (on $\ell$)')
ax[0].loglog(y,(1-np.exp(-y/A))**2,'r--',label=r'$f_d^2$ (on $\nu_T$)')
ax[0].loglog(y,1-np.exp(-(y/A)**3),'b-.',label=r'Piomelli $1-e^{-(y^+/A^+)^3}$')
ax[0].loglog([0.3,3],[(0.3/A)**3*3,(3/A)**3*3],'k:',lw=0.8);ax[0].text(0.35,1e-4,r'$y^{+3}$',fontsize=8)
ax[0].set_xlabel(r'$y^+$');ax[0].set_ylabel(r'damping factor on $\nu_T$');ax[0].set_ylim(1e-6,2);ax[0].set_xlim(0.1,200);ax[0].legend(fontsize=7.2,loc='lower right')
X,Z,Y=sp.symbols('X Z Y');A_=1+0.4*sp.cos(X)*sp.sin(2*Z);C_=0.3*sp.sin(X+Z);B_=0.5*sp.cos(Z);E_=0.4*sp.sin(X)
u=A_*Y+B_*Y**2;w=C_*Y+E_*Y**2;v=-(sp.diff(A_,X)+sp.diff(C_,Z))*Y**2/2-(sp.diff(B_,X)+sp.diff(E_,Z))*Y**3/3
vel=[u,v,w];co=[X,Y,Z];g=sp.Matrix(3,3,lambda i,j:sp.diff(vel[i],co[j]))
gf=sp.lambdify((X,Y,Z),g,'numpy')
def nus(yy,x0=0.7,z0=1.1):
    G=np.array(gf(x0,yy,z0),float);S=0.5*(G+G.T);G2=G@G;Sd=0.5*(G2+G2.T)-np.trace(G2)/3*np.eye(3)
    SS=np.sum(S*S);SdSd=np.sum(Sd*Sd)
    smag=np.sqrt(2*SS);wale=SdSd**1.5/(SS**2.5+SdSd**1.25)
    return smag,wale
ys=np.logspace(-3,-0.5,50);r=np.array([nus(a) for a in ys])
wn=r[:,1]/r[-1,1];ax[1].loglog(ys,r[:,0]/r[0,0],'b--',label='Smagorinsky');ax[1].loglog(ys,wn,'r-',label='WALE')
ax[1].loglog([0.002,0.02],[3*wn[0]*(0.002/ys[0])**3,3*wn[0]*(0.02/ys[0])**3],'k:',lw=0.8);ax[1].text(0.0035,2e-6,r'$y^3$')
ax[1].set_xlabel(r'$y/\ell$ (distance from wall)');ax[1].set_ylabel(r'$\nu_T/(C\Delta)^2$ (scaled)');ax[1].legend(fontsize=8,loc='lower right')
slope=np.polyfit(np.log(ys[:20]),np.log(r[:20,1]),1)[0];print('WALE slope',slope,'smag slope',np.polyfit(np.log(ys[:20]),np.log(r[:20,0]),1)[0])
fig.tight_layout();save(fig,'ch14_wall',params=dict(Aplus=A,wale_slope=slope))
