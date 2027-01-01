import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
nua,nuw=1.5e-5,1.0e-6
pts=[('bacterium',2e-6,3e-5,nuw,'b'),('fly wing',3e-3,1.0,nua,'r'),('swimmer',2.0,1.5,nuw,'b'),('cyclist',1.7,10.,nua,'r'),('aorta',0.025,0.4,3.3e-6,'b'),
('airliner chord',5.,250.,nua,'r'),('tanker',300.,8.,nuw,'b'),('hurricane',5e5,50.,nua,'r')]
for n,L,U,nu,c in pts: print(n,'Re=%.2e'%(U*L/nu))
fig,ax=plt.subplots(figsize=(5.6,3.8));L=np.logspace(-6,6,10)
for e in range(-4,12,3): ax.loglog(L,10**e*nua/L,'k:',lw=0.8);ax.annotate(r'Re=$10^{%d}$'%e,(10**(-1.5),10**e*nua/10**(-1.5)),fontsize=7,rotation=-40)
for n,L0,U,nu,c in pts: ax.plot(L0,U,'o',c=c);ax.annotate(n,(L0,U),fontsize=7,xytext=(3,3),textcoords='offset points')
ax.set_ylim(1e-6,1e4);ax.set_xlim(1e-6,1e7);ax.set_xlabel(r'length scale $L$ (m)');ax.set_ylabel(r'speed $U$ (m/s)')
fig.tight_layout()
fs.save(fig,'ch24_more3_remap',params=dict(nu_air=nua))
