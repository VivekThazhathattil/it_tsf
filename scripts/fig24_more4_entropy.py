import numpy as np, figstyle as fs
from scipy.special import erf
import matplotlib.pyplot as plt
nu,a=1e-6,1e-3   # water; top-hat vorticity layer of half-thickness a=1 mm
y=np.linspace(-0.03,0.03,120001);dy=y[1]-y[0]
def p(t):
    if t==0: return np.where(abs(y)<a,1/(2*a),0.)
    s=np.sqrt(4*nu*t);return (erf((y+a)/s)-erf((y-a)/s))/(4*a)
def ent(pp):
    m=pp>1e-300;return -np.sum(pp[m]*np.log2(pp[m]))*dy
def fisher(pp):
    g=np.gradient(pp,dy);m=pp>1e-300;return np.sum(g[m]**2/pp[m])*dy
ts=np.logspace(-3,1.3,60);h=np.array([ent(p(t)) for t in ts]);var=a**2/3+2*nu*ts
hg=0.5*np.log2(2*np.pi*np.e*var);D=hg-h
print('var check',np.sum(y**2*p(10.))*dy,a**2/3+2*nu*10)
t0=1.0;dt=1e-3;dh=(ent(p(t0+dt))-ent(p(t0-dt)))/(2*dt)*np.log(2);print('dh/dt nats',dh,'nu*J',nu*fisher(p(t0))*1,'int p',np.sum(p(t0))*dy)
for t in (0.001,0.1,0.3,1,10): i=np.argmin(abs(ts-t));print(t,'h bits',h[i],'hg',hg[i],'D bits',D[i],'D nats-ish',D[i]*np.log(2))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
for t,c,ls in [(0,"k","-"),(0.1,"r","--"),(0.5,"b","-."),(3,"c",":")]: ax[0].plot(y*1e3,p(t)*1e-3,c=c,ls=ls,label=r'$t=%g$ s'%t)
ax[0].set_xlim(-8,8);ax[0].set_xlabel('$y$ (mm)');ax[0].set_ylabel(r'$p=\omega/\Gamma$ (mm$^{-1}$)');ax[0].legend()
ax[1].semilogx(ts,h,'k-',label=r'$h$, top-hat start');ax[1].semilogx(ts,hg,'r--',label=r'$h$, Gaussian of same variance')
ax[1].set_xlabel('$t$ (s)');ax[1].set_ylabel(r'$h$ (bits, $y$ in m)');ax[1].legend(loc='upper left')
fig.tight_layout();fs.save(fig,'ch24_more4_entropy',params=dict(nu=nu,a=a))
