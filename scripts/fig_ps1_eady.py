import numpy as np, matplotlib.pyplot as plt, figstyle as fs
m=np.linspace(0.01,3.5,1000)
s=np.sqrt(np.maximum((1/np.tanh(m/2)-m/2)*(m/2-np.tanh(m/2)),0))
fig,ax=plt.subplots(figsize=(4.6,3.2))
ax.plot(m,s,'k-'); i=s.argmax(); ax.plot(m[i],s[i],'ro'); ax.axvline(2.3994,color='b',ls='--',lw=1)
ax.annotate(r'max $0.31$ at $\mu=1.61$',(m[i],s[i]),(2.0,0.33),fontsize=9,arrowprops=dict(arrowstyle='-',color='r'),color='r')
ax.text(2.42,0.05,r'cutoff $\mu=2.40$',color='b',fontsize=8)
ax.set_xlabel(r'$\mu=NKH/f$ (scaled wavenumber)'); ax.set_ylabel(r'$\sigma N/(f\Lambda)$ (scaled growth rate)'); ax.set_ylim(0,0.38)
fs.save(fig,'ch28_ps_eady',params=dict(model='Eady, f-plane, rigid lids'))
