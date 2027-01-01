from figstyle import *
W=1.0;fc=4.0;t=np.linspace(-6,6,24001);dt=t[1]-t[0]
psi=lambda m,i:np.sqrt(2*W)*(np.cos if i==1 else np.sin)(2*np.pi*fc*t)*np.sinc(W*(t-m/W))
G=np.array([[np.sum(psi(m,i)*psi(m2,i2))*dt for m2 in (0,1) for i2 in (1,2)] for m in (0,1) for i in (1,2)]);print(np.round(G,2))
fig,ax=plt.subplots(2,1,figsize=(6.2,4.6))
ax[0].plot(t,psi(0,1),'r-',lw=1,label=r'$\psi_{0,1}$ (cos, $m=0$)');ax[0].plot(t,psi(1,1),'b--',lw=1,label=r'$\psi_{1,1}$ (cos, $m=1$)');ax[0].plot(t,psi(0,2),'k-.',lw=0.8,label=r'$\psi_{0,2}$ (sin, $m=0$)')
ax[0].plot(t,np.sqrt(2*W)*np.sinc(W*t),color='g',ls=':',lw=1.2,label=r'envelope $\sqrt{2W}\,\mathrm{sinc}(Wt)$')
ax[0].set_xlim(-4,4);ax[0].set_ylim(-1.6,2.9);ax[0].set_xlabel('$Wt$');ax[0].set_ylabel('basis function');ax[0].legend(ncol=2,fontsize=7.5,loc='upper right')
f=np.linspace(-6,6,1201);S=((abs(f-fc)<=W/2)|(abs(f+fc)<=W/2)).astype(float);B=(abs(f)<=W/2).astype(float)
ax[1].plot(f,S,'r-',label='passband $|X(f)|$ (real signal)');ax[1].plot(f,B*0.6,'b--',label=r'complex baseband $|\tilde X(f)|$ (shifted by $-f_c$)')
ax[1].set_xlim(-6,6);ax[1].set_ylim(0,1.4);ax[1].set_xlabel('$f/W$ (with $f_c=4W$)');ax[1].set_ylabel('spectrum (arb.)');ax[1].legend(loc='upper center',fontsize=8)
fig.subplots_adjust(hspace=0.4);save(fig,'ch06_passband',params=dict(W=W,fc=fc))
