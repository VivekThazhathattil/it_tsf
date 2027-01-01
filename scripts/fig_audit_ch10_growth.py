"""Audit figure ch10: growth of the width delta(x) of canonical turbulent flows (power laws, arbitrary prefactors)."""
from figstyle import *
x=np.logspace(0,2,50)
fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.loglog(x,0.1*x,'k-',label=r'jet, mixing layer: $\propto x$'); ax.loglog(x,0.3*x**0.5,'r--',label=r'plane wake: $\propto x^{1/2}$')
ax.loglog(x,0.5*x**(1/3),'b-.',label=r'round wake: $\propto x^{1/3}$'); ax.loglog(x,0.5*x**0.4,'c:',label=r'grid turbulence $L$ ($n=6/5$): $\propto x^{2/5}$')
ax.set_xlim(1,100); ax.set_ylim(0.1,10); ax.set_xticks([1,10,100]); ax.set_xticklabels(['1','10','100']); ax.set_yticks([0.1,1,10]); ax.set_yticklabels(['0.1','1','10'])
ax.set_xlabel(r'$x-x_0$ (arbitrary units)'); ax.set_ylabel(r'width $\delta$ or $L$ (arbitrary units)'); ax.legend(loc='upper left')
save(fig,'ch10_audit_growth',params=dict(note='slopes only; prefactors arbitrary'))
