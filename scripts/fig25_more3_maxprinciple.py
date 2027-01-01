import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
nu,V=0.01,0.5;n=401;y=np.linspace(0,1,n);dy=y[1]-y[0];dt=0.2*dy**2/nu;dt=min(dt,0.5*dy/V)
w=np.exp(-((y-0.5)/0.1)**2)*0.8;w[0]=0.0;w[-1]=0.0;t=0;rec={};mx=[];ts=[]
tw=lambda t:0.5*np.sin(2*np.pi*t/1.5)+0.5   # wall vorticity prescribed 0..1
for step in range(int(1.5/dt)):
    wn=w.copy()
    wn[1:-1]=w[1:-1]-V*dt*(w[2:]-w[:-2])/(2*dy)+nu*dt*(w[2:]-2*w[1:-1]+w[:-2])/dy**2
    t+=dt;wn[0]=tw(t);wn[-1]=0.0;w=wn
    mx.append(w[1:-1].max());ts.append(t)
    for r in (0.0,0.3,0.7,1.2):
        if r not in rec and t>=r: rec[r]=w.copy()
print('max interior',max(mx),'max wall',1.0,'min interior',w.min(),'dt',dt)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
for (r,s),c,ls in zip(rec.items(),'krbc',['-','--','-.',':']): ax[0].plot(y,s,c=c,ls=ls,label='$t=%.1f$'%r)
ax[0].set_xlabel('$y$');ax[0].set_ylabel(r'$\omega$');ax[0].legend(fontsize=7)
ax[1].plot(ts,mx,'k-',label='interior maximum');ax[1].plot(ts,tw(np.array(ts)),'r--',label='wall value');ax[1].axhline(0.8,c='b',ls='-.',label='initial maximum');ax[1].set_xlabel('$t$');ax[1].set_ylabel(r'$\omega$');ax[1].legend(fontsize=7)
fig.tight_layout()
fs.save(fig,'ch25_more3_maxprinciple',params=dict(nu=nu,V=V))
