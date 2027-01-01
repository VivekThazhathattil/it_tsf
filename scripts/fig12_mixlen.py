from figstyle import *
from scipy.integrate import cumulative_trapezoid as ct
def solve(Ret,n=40000):
    nu=1/Ret
    y=(1-np.cos(np.pi*np.linspace(0,1,n)/2))*1.0   # clustered at wall
    yp=y*Ret; lm=h(y)*(1-np.exp(-yp/26)); G=(-nu+np.sqrt(nu**2+4*lm**2*(1-y)))/(2*lm**2+1e-300)
    G[0]=1/nu; U=ct(G,y,initial=0); return y,yp,lm,G,U,nu
def h(y): e=1-y; return 0.14-0.08*e**2-0.06*e**4
fig,ax=plt.subplots(1,3,figsize=(9.6,3.0))
for Ret,c,l in [(180,'b','--'),(1000,'r','-'),(5200,'k',':')]:
    y,yp,lm,G,U,nu=solve(Ret); nut=lm**2*G
    ax[0].semilogx(yp[1:],U[1:],c=c,ls=l,label=r'$Re_\tau=%d$'%Ret)
    ax[1].plot(y,nut*Ret,c=c,ls=l); ax[2].plot(y,lm,c=c,ls=l)
    Ub=np.trapezoid(U,y); print(Ret,'Ub+',Ub,'cf',2/Ub**2,'Reb',2*Ub*Ret,'Dean cf',0.073*(2*Ub*Ret)**-.25)
yy=np.logspace(0.3,3.7,50); ax[0].semilogx(yy,np.log(yy)/0.41+5.2,'k-',lw=0.6,alpha=.6); ax[0].semilogx(np.linspace(1,12,20),np.linspace(1,12,20),'g-',lw=0.8)
ax[0].set_xlim(1,6000); ax[0].set_ylim(0,28); ax[0].set_xlabel(r'$y^+$'); ax[0].set_ylabel(r'$U^+$'); ax[0].legend(loc='upper left')
ax[0].text(1.4,6.5,r'$U^+=y^+$',color='g',fontsize=8); ax[0].text(120,10.5,r'$\kappa^{-1}\ln y^++5.2$',fontsize=8,rotation=33)
ax[1].set_xlabel(r'$y/h$'); ax[1].set_ylabel(r'$\nu_t/(\nu)$'); ax[1].set_xlim(0,1); ax[1].set_ylim(0,None)
ax[2].set_xlabel(r'$y/h$'); ax[2].set_ylabel(r'$l_m/h$'); ax[2].plot([0,0.4],[0,0.16],'k-',lw=.5); ax[2].set_xlim(0,1); ax[2].set_ylim(0,0.15)
ax[2].text(0.05,0.13,r'$\kappa y/h$',fontsize=8)
fig.tight_layout(); save(fig,'ch12_mixlen_channel',params=dict(Ret=[180,1000,5200],Nikuradse='0.14-0.08(1-y)^2-0.06(1-y)^4',VanDriestA=26,note='model curves'))
# regions plot with stresses
Ret=1000; y,yp,lm,G,U,nu=solve(Ret); tv=nu*G; tt=lm**2*G**2
fig,ax=plt.subplots(1,2,figsize=(8.4,3.1))
a=ax[0]; a.semilogx(yp[1:],U[1:],'r-'); 
for lo,hi,col,t in [(0.5,5,'c','viscous\nsublayer'),(5,30,'y','buffer'),(30,0.2*Ret,'g','log layer'),(0.2*Ret,Ret,'m','outer')]:
    a.axvspan(lo,hi,color=col,alpha=.12,lw=0); a.text(np.sqrt(lo*hi),1.0,t,ha='center',fontsize=7.5)
a.semilogx(yy,np.log(yy)/0.41+5.2,'k:',lw=.8); a.set_xlim(1,1000); a.set_ylim(0,25); a.set_xlabel(r'$y^+$'); a.set_ylabel(r'$U^+$')
b=ax[1]; b.semilogx(yp[1:],tv[1:],'b--',label=r'viscous $\nu\,\mathrm{d}U/\mathrm{d}y$'); b.semilogx(yp[1:],tt[1:],'r-.',label=r'turbulent $-\overline{u'+"'"+r'v'+"'"+r'}$'); b.semilogx(yp[1:],(tv+tt)[1:],'k-',label=r'total $=1-y/h$')
b.set_xlim(1,1000); b.set_ylim(0,1.05); b.set_xlabel(r'$y^+$'); b.set_ylabel(r'stress$/u_\tau^2$'); b.legend(loc='center left',fontsize=8)
fig.tight_layout(); save(fig,'ch12_wall_regions',params=dict(Ret=1000,note='mixing-length model curves'))
