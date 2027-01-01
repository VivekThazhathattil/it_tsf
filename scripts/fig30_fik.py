import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.integrate import cumulative_trapezoid as ct, trapezoid as tz
def channel(Rt,kap=0.41,A=25.4,n=20000):
    eta=(1-np.cos(np.linspace(0,np.pi/2,n)))  # clustered at wall, 0..1
    eta=eta[:-1].tolist()+[1.0]; eta=np.array(eta); yp=eta*Rt
    nut=0.5*np.sqrt(1+(kap*Rt/3*(2*eta-eta**2)*(3-4*eta+2*eta**2)*(1-np.exp(-yp/A)))**2)-0.5
    dU=(1-eta)/(1+nut); U=ct(dU,yp,initial=0); uv=nut*dU   # -u'v'^+
    Ub=tz(U,eta); return eta,yp,U,dU,uv,Ub
out={}
fig,ax=plt.subplots(1,2,figsize=(9,3.5))
for Rt,ls,c in [(180,'-','k'),(1000,'--','r')]:
    eta,yp,U,dU,uv,Ub=channel(Rt)
    Reh=Ub*Rt; lam=6/Reh; turb=6*tz((1-eta)*uv,eta)/Ub**2; cf=2/Ub**2
    out[Rt]=(Ub,Reh,cf,lam,turb,lam+turb)
    ax[0].semilogx(yp[1:],uv[1:],ls=ls,color=c,label=r'$-\overline{u^\prime v^\prime}^+$, $Re_\tau=%d$'%Rt)
    ax[0].semilogx(yp[1:],(1-eta[1:]),ls=':',color=c,lw=0.8)
    ax[1].plot(eta,6*(1-eta)*uv/Ub**2/cf,ls=ls,color=c,label=r'$Re_\tau=%d$'%Rt)
ax[0].set_xlabel(r'$y^+$');ax[0].set_ylabel(r'stress$/u_\tau^2$');ax[0].legend(loc='center left');ax[0].set_xlim(1,1000)
ax[1].set_xlabel(r'$y/h$');ax[1].set_ylabel(r'$6(1-y/h)(-\overline{u^\prime v^\prime})/(U_b^2 C_f)$');ax[1].legend()
fs.save(fig,'ch30_fik',params=dict(model='Cess eddy viscosity',kappa=0.41,A=25.4))
for k,v in out.items(): print(k,[round(x,5) for x in v])
