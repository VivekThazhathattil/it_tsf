import numpy as np, figstyle as fs
from scipy.integrate import quad
import matplotlib.pyplot as plt
def ratio(prof):
    Ub=quad(lambda s:prof(s)*2*s,0,1)[0];m2=quad(lambda s:prof(s)**2*2*s,0,1)[0]   # s=r/R
    w=quad(lambda s:(prof(s)-Ub)*Ub*2*s,0,1)[0];return Ub,m2/Ub**2,w
print('parabola',ratio(lambda s:1-s**2))
for n in (1,2,4,7,10,20,50): Ub,r,w=ratio(lambda s,n=n:(1-s)**(1/n));print('n',n,'Ub/Umax',Ub,'E/Eplug',r,'cross-term',w)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
s=np.linspace(0,1,200)
for lab,f,c,ls in [('parabola (laminar)',lambda s:1-s**2,'k','-'),('1/7 power law',lambda s:(1-s)**(1/7),'r','--'),('1/20 power law',lambda s:(1-s)**(1/20),'b','-.')]:
    Ub=ratio(f)[0];ax[0].plot(s,f(s)/Ub,c=c,ls=ls,label=lab)
ax[0].axhline(1,c='g',ls=':',label='plug flow (potential)');ax[0].set_xlabel('$r/R$');ax[0].set_ylabel(r'$u/U_b$');ax[0].legend(fontsize=7)
ns=np.linspace(1,60,60);ax[1].plot(ns,[ratio(lambda s,n=n:(1-s)**(1/n))[1] for n in ns],'k-',label=r'$u\propto(1-r/R)^{1/n}$')
ax[1].axhline(4/3,c='r',ls='--',label='parabola, 4/3');ax[1].axhline(1,c='g',ls=':',label='plug flow, 1')
ax[1].set_xlabel('exponent $n$');ax[1].set_ylabel(r'$E/E_{\rm plug}$');ax[1].legend(fontsize=7)
fig.tight_layout();fs.save(fig,'ch25_more4_kelvin')
