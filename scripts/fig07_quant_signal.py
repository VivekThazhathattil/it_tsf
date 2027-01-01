from figstyle import *
rng=np.random.default_rng(3);n=4000;a=0.95
z=np.zeros(n);w=rng.standard_normal(n)*np.sqrt(1-a*a)
for i in range(1,n): z[i]=a*z[i-1]+w[i]
c=np.array([-1.510,-0.453,0.453,1.510]);t=np.array([-0.981,0,0.981])
q=c[np.searchsorted(t,z)];D=np.mean((z-q)**2);print('D',D,'var',z.var(),'SNR dB',10*np.log10(z.var()/D))
fig,ax=plt.subplots(figsize=(6.4,2.6));k=np.arange(300)
ax.plot(k,z[:300],'k-',lw=1,label=r'$u(t)/u_{\rm rms}$');ax.step(k,q[:300],'r-',where='mid',lw=1.0,label=r'2-bit reconstruction')
for ci in c: ax.axhline(ci,color='0.7',lw=.5,ls=':')
ax.set_xlabel('sample index $i$');ax.set_ylabel('velocity fluctuation');ax.legend(ncol=2,loc='upper center');ax.set_xlim(0,300);ax.set_ylim(-3,3.6)
save(fig,'ch07_quant_signal',params=dict(alpha=a,levels=c.tolist(),D=D))
