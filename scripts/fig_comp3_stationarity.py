import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,figstyle as fs,matplotlib.pyplot as plt
rng=np.random.default_rng(5)
dt=0.5;T=2000.;n=int(T/dt);t=np.arange(n)*dt
# model: k(t)=k_inf+(k0-k_inf)exp(-t/tr)+OU fluctuation (std s, correlation time Ti)
k0,kinf,tr,s,Ti=3.0,1.0,100.,0.15,5.
f=np.empty(n);f[0]=0;a=np.exp(-dt/Ti)
for i in range(1,n): f[i]=a*f[i-1]+np.sqrt(1-a*a)*rng.standard_normal()
k=kinf+(k0-kinf)*np.exp(-t/tr)+s*f
bl=200.;nb=int(bl/dt);nbk=n//nb
bm=k[:nbk*nb].reshape(nbk,nb).mean(1);se=s*np.sqrt(2*Ti/bl)
print('block means (block=200):',bm.round(3));print('std error of a block mean (stationary part) =',round(se,4))
# discard rule: first block index after which all block means lie within 3 se of the mean of the last half
ref=bm[nbk//2:].mean();idx=[i for i in range(nbk) if np.all(abs(bm[i:]-ref)<3*se)][0]
print('reference mean (last half)=',ref.round(4),' first stationary block index',idx,' => discard t <',idx*bl)
cm=np.cumsum(k)/np.arange(1,n+1)
print('cumulative mean at T=2000:',cm[-1].round(4),' vs stationary mean 1.0; mean after discarding 600:',k[int(600/dt):].mean().round(4))
fig,ax=plt.subplots(figsize=(5.4,3.3))
ax.plot(t,k,color='0.7',lw=0.4,label=r'$k(t)$')
ax.plot(t,cm,'r--',label='cumulative mean from $t=0$')
ax.step(np.arange(nbk)*bl+bl/2,bm,where='mid',color='b',marker='o',ms=3,ls='-.',label='block means ($200$ time units)')
ax.axhline(1.0,color='k',lw=0.8,ls=':');ax.axvline(idx*bl,color='g',ls='-',lw=0.9,label='start of stationary window')
ax.set_xlabel('$t$');ax.set_ylabel(r'$k(t)$ (arbitrary units)');ax.legend(loc='upper right',fontsize=8);ax.set_ylim(0.4,3.6)
fig.tight_layout();fs.save(fig,'ch13_comp_stationarity',params=dict(k0=k0,kinf=kinf,tr=tr,s=s,Ti=Ti))
