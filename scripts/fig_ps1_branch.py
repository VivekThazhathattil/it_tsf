import numpy as np, matplotlib.pyplot as plt, figstyle as fs
th=np.linspace(-np.pi,3*np.pi,4001); z=np.exp(1j*th)
def brk(y,thr):
    y=y.copy(); j=np.where(np.abs(np.diff(y))>thr)[0]; y[j]=np.nan; y[j+1]=np.nan; return y
fig,ax=plt.subplots(1,2,figsize=(8.4,3.3))
a=ax[0]
a.plot(th/np.pi,np.sin(th/2),'k-',label='continued')
a.plot(th/np.pi,brk(np.sqrt(z).imag,0.5),'r--',label='principal branch')
a.set_xlabel(r'$\theta/\pi$ (angle travelled round $z=e^{i\theta}$)'); a.set_ylabel(r'Im $\sqrt{z}$'); a.legend(loc='upper left',fontsize=8)
b=ax[1]
b.plot(th/np.pi,th/np.pi,'k-',label='continued')
b.plot(th/np.pi,brk(np.angle(z)/np.pi,1),'r--',label='principal branch')
b.set_xlabel(r'$\theta/\pi$'); b.set_ylabel(r'Im log $z/\pi$'); b.legend(loc='upper left',fontsize=8)
for q in ax:
    for v in (-1,1,3): q.axvline(v,color='b',ls=':',lw=0.8)
fs.save(fig,'ch38_ps_branch',params=dict(note='sqrt and log continued vs principal branch round the unit circle'))
