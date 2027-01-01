import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.optimize import brentq
kap=0.41
def spalding(yp,k=0.41,B=5.0):
    f=lambda u: u+np.exp(-k*B)*(np.exp(k*u)-1-k*u-(k*u)**2/2-(k*u)**3/6)-yp
    return brentq(f,1e-12,40)
def musker(y): return 5.424*np.arctan((2*y-8.15)/16.7)+np.log10((y+10.6)**9.6/(y**2-8.15*y+86)**2)-3.52
def reichardt(y): return np.log(1+kap*y)/kap+7.8*(1-np.exp(-y/11)-y/11*np.exp(-y/3))
def vandriest(y,A=26.):
    f=lambda s,yy: 2/(1+np.sqrt(1+4*kap**2*yy**2*(1-np.exp(-yy/A))**2))
    from scipy.integrate import cumulative_trapezoid
    yf=np.logspace(-3,4,20000); Uf=cumulative_trapezoid(f(0,yf),yf,initial=0)+yf[0]
    return np.interp(y,yf,Uf)
y=np.logspace(-1,3.5,400)
log=np.log(y)/kap+5.0; vis=y
U={'Spalding':np.array([spalding(v) for v in y]),'Musker':musker(y),'Reichardt':reichardt(y),'van Driest':vandriest(y)}
fig,ax=plt.subplots(1,2,figsize=(9,3.5))
ax[0].semilogx(y,vis,'k:',label=r'$U^+=y^+$'); ax[0].semilogx(y[y>8],log[y>8],'k-',lw=0.8,label=r'$\ln y^+/0.41+5.0$')
for (n,u),ls,c in zip(U.items(),['--','-.',(0,(5,1,1,1,1,1)),'-'],'rbmg'): ax[0].semilogx(y,u,ls=ls,color=c,label=n)
ax[0].set_ylim(0,26);ax[0].set_xlim(0.1,3000);ax[0].set_xlabel(r'$y^+$');ax[0].set_ylabel(r'$U^+$');ax[0].legend(loc='upper left')
for (n,u),ls,c in zip(U.items(),['--','-.',(0,(5,1,1,1,1,1)),'-'],'rbmg'):
    ax[1].semilogx(y[1:-1],y[1:-1]*np.gradient(u,y)[1:-1],ls=ls,color=c,label=n)
ax[1].axhline(1/kap,color='k',lw=0.7); ax[1].set_xlim(1,3000); ax[1].set_ylim(0,6)
ax[1].set_xlabel(r'$y^+$');ax[1].set_ylabel(r'$\Xi=y^+\,\mathrm{d}U^+/\mathrm{d}y^+$')
ax[1].text(1.5,2.0,r'$1/\kappa=2.44$')
fs.save(fig,'ch30_profiles',params=dict(kappa=kap,B=5.0,A=26))
print({n:(u[np.argmin(abs(y-5))],u[np.argmin(abs(y-30))],u[np.argmin(abs(y-1000))]) for n,u in U.items()}, np.log(1000)/kap+5)
for n,u in U.items():
    d=y*np.gradient(u,y); i=(y>5)&(y<60); print(n,'max Xi 5<y<60', d[i].max(), 'at', y[i][d[i].argmax()])
