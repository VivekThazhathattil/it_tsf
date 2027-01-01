import numpy as np, figstyle as fs
from scipy.special import erf
import matplotlib.pyplot as plt
rng=np.random.default_rng(1)
G0,rc,sig,D=0.05,5e-3,0.05,1e-3   # circulation, core radius, noise per component (m/s), PIV spacing
def vel(x,y):
    r2=x*x+y*y+1e-30;f=G0/(2*np.pi*r2)*(1-np.exp(-r2/rc**2));return -f*y,f*x
print('peak u_theta',G0/(2*np.pi*rc)*0.7153,'omega0',G0/(np.pi*rc**2),'noise omega central diff',sig/D)
def circ(n,noise):
    # square loop half-side n*D, grid points on loop, trapezoid in sample spacing
    k=np.arange(-n,n+1)*D;pts=[];
    bot=[(x,-n*D,1,0) for x in k[:-1]];right=[(n*D,y,0,1) for y in k[:-1]];top=[(x,n*D,-1,0) for x in k[1:][::-1]];left=[(-n*D,y,0,-1) for y in k[1:][::-1]]
    P=np.array(bot+right+top+left);u,v=vel(P[:,0],P[:,1]);ut=u*P[:,2]+v*P[:,3]
    if noise: ut=ut+rng.normal(0,sig,(noise,len(ut)));return ut.sum(1)*D
    return np.array([ut.sum()*D])
ns=np.array([1,2,3,4,6,8,10,14,20,30]);Rm=ns*D
bias=[];std=[]
for n in ns:
    e=circ(n,0)[0];bias.append(e-G0);std.append(np.std(circ(n,4000)))
bias=np.array(bias);std=np.array(std)
th_bias=G0*(erf(Rm/rc)**2-1);th_std=sig*np.sqrt(8*Rm*D)
for n,b,tb,s,ts in zip(ns,bias,th_bias,std,th_std):print(n,'R mm',n*D*1e3,'bias',b,'theory',tb,'std',s,'theory',ts,'rms',np.hypot(b,s))
rms=np.hypot(bias,std)/G0*100;print('best',ns[np.argmin(rms)],rms.min())
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
x=np.linspace(-15,15,121)*1e-3;X,Y=np.meshgrid(x,x);u,v=vel(X,Y);om=np.gradient(v,x,axis=1)-np.gradient(u,x,axis=0)
ax[0].plot(Rm*1e3,np.abs(bias)/G0*100,'k-',label='truncation bias');ax[0].plot(Rm*1e3,std/G0*100,'r--',label='noise (std)');ax[0].plot(Rm*1e3,rms,'b-.',label='rms total')
rr=np.linspace(1e-3,30e-3,200);ax[0].plot(rr*1e3,np.sqrt((1-erf(rr/rc)**2)**2+(sig*np.sqrt(8*rr*D)/G0)**2)*100,'b:',lw=0.8)
ax[0].set_yscale('log');ax[0].set_xlabel('loop half-side $R$ (mm)');ax[0].set_ylabel(r'error in $\Gamma$ (\% of $\Gamma_0$)');ax[0].legend(fontsize=7)
ax[1].plot(Rm*1e3,G0*erf(Rm/rc)**2*1e3,'k-',label=r'$\Gamma_0\,\mathrm{erf}^2(R/r_c)$ (no noise)')
g=G0+bias+rng.normal(0,std);ax[1].errorbar(Rm*1e3,(G0+bias)*1e3,yerr=std*1e3,fmt='ro',ms=3,capsize=2,label=r'mean $\pm$ std, noisy')
ax[1].axhline(G0*1e3,c='b',ls='--',lw=0.8,label=r'true $\Gamma_0$');ax[1].set_xlabel('loop half-side $R$ (mm)');ax[1].set_ylabel(r'$\Gamma$ ($10^{-3}$ m$^2$/s)');ax[1].legend(fontsize=7,loc='lower right')
fig.tight_layout();fs.save(fig,'ch25_more4_piv',params=dict(G0=G0,rc=rc,sig=sig,D=D))
