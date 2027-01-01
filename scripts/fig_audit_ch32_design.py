"""ch32 audit (corrected rms error sqrt(TI/2T)): statistical uncertainty of mean and rms for a hot-wire record (design problem)."""
from figstyle import *
U=8.5;ur=0.4;TI=0.06/U;T=np.logspace(-1,3,200)
em=1.96*ur*np.sqrt(2*TI/T)/U*100;er=np.sqrt(TI/(2*T))*100
T1=2*TI*ur**2*(U*0.01/1.96)**-2;T2=TI/(2*0.01**2);print(TI,T1,T2,T2*25e3)
fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.loglog(T,em,'k-',label=r'mean, 95\% half-width / $U$');ax.loglog(T,er,'r--',label=r'rms, $1\sigma$ / $u_{\rm rms}$')
ax.plot([T1],[1],'ko');ax.plot([T2],[1],'rs');ax.axhline(1,color='b',ls=':',lw=0.7)
ax.set_xlabel('record length $T$ (s)');ax.set_ylabel('relative uncertainty (\\%)');ax.legend(fontsize=8)
fig.tight_layout();save(fig,'ch32_audit_design',params=dict(U=U,urms=ur,TI=TI))
