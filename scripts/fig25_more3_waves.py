import numpy as np, figstyle as fs
from scipy.optimize import brentq
import matplotlib.pyplot as plt
g,rho,H0,T=9.81,1025.,3.,10.;w=2*np.pi/T
def kk(h): return brentq(lambda k:w**2-g*k*np.tanh(k*h),1e-6,10)
def cg(h):
    k=kk(h);n=0.5*(1+2*k*h/np.sinh(2*k*h));return n*w/k
cg0=g*T/(4*np.pi);E0=rho*g*H0**2/8;print('lam0',g*T**2/(2*np.pi),'cg0',cg0,'E0',E0,'P0',E0*cg0)
hs=np.linspace(2,100,500);H=H0*np.sqrt(cg0/np.array([cg(h) for h in hs]))
for h in (50,20,10,5,4,3): print(h,'k h',kk(h)*h,'H',H0*np.sqrt(cg0/cg(h)),'0.78h',0.78*h,'c',w/kk(h),'cg',cg(h))
hb=brentq(lambda h:H0*np.sqrt(cg0/cg(h))-0.78*h,2,30);print('break depth',hb,H0*np.sqrt(cg0/cg(hb)))
fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.plot(hs,H,'k-',label='energy-flux conservation');ax.plot(hs,0.78*hs,'r--',label=r'breaking limit $0.78\,h$')
ax.plot(hs,H0*(hs/hs[-1])**-0.25*H[-1]/H0,'b-.',label=r'Green: $h^{-1/4}$ (shallow only)')
ax.set_xlim(0,60);ax.set_ylim(0,6);ax.set_xlabel('depth $h$ (m)');ax.set_ylabel('wave height $H$ (m)');ax.legend(fontsize=7)
fig.tight_layout()
fs.save(fig,'ch25_more3_waves',params=dict(H0=H0,T=T))
