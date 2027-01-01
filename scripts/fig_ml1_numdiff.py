import numpy as np, matplotlib.pyplot as plt, figstyle as fs
h=10.0**-np.linspace(1,16,60); e=np.e
fd=np.abs((np.exp(1+h)-np.exp(1))/h-e); cd=np.abs((np.exp(1+h)-np.exp(1-h))/(2*h)-e); cs=np.abs(np.imag(np.exp(1+1j*h))/h-e)
fig,ax=plt.subplots()
ax.loglog(h,fd,'k-',label='forward difference'); ax.loglog(h,cd,'r--',label='central difference'); ax.loglog(h,np.maximum(cs,1e-17),'b-.',label='complex step')
ax.axvline(np.sqrt(2.2e-16),color='k',ls=':',lw=0.8); ax.axvline(2.2e-16**(1/3),color='r',ls=':',lw=0.8)
ax.set_xlabel('step $h$'); ax.set_ylabel(r'error of $f^{\prime}(1)$, $f=\mathrm{e}^x$'); ax.legend(loc='upper center'); ax.set_ylim(1e-17,1e4)
fs.save(fig,'ch33_ml_numdiff',params=dict(f='exp',x=1))
