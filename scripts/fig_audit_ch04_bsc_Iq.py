from figstyle import *
h=lambda p: -p*np.log2(p)-(1-p)*np.log2(1-p)
q=np.linspace(1e-6,1-1e-6,600)
fig,ax=plt.subplots(figsize=(4.6,3.2))
for p,c,ls in [(0.01,'k','-'),(0.11,'r','--'),(0.25,'b','-.'),(0.4,'m',':')]:
    I=h(p+q*(1-2*p))-h(p);ax.plot(q,I,c,ls=ls,label=r'$p=%g$'%p);ax.plot(.5,1-h(p),c+'o',ms=4)
ax.set_xlim(0,1);ax.set_ylim(0,1.25);ax.set_xticks([0,.25,.5,.75,1]);ax.set_yticks([0,.25,.5,.75,1])
ax.set_xlabel(r'input bias $q=P(X=1)$');ax.set_ylabel(r'$I(X;Y)$ (bit per use)');ax.legend(loc='upper center',ncol=4,columnspacing=.8,handlelength=1.6)
save(fig,'ch04_audit_bsc_Iq',params=dict(p=[.01,.11,.25,.4]))
