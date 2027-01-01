from figstyle import *
x=np.logspace(-1,3,200)
fig,ax=plt.subplots(figsize=(5.2,3.3))
for W,c,l in ((1,'r','-'),(10,'b','--'),(100,'g','-.')): ax.loglog(x,W*np.log2(1+x/W),color=c,ls=l,label=rf'$W={W}$ kHz')
ax.loglog(x,x*np.log2(np.e),'k:',label=r'$C_\infty=(P/N_0)\log_2e$')
ax.set_xlabel(r'$P/N_0$ [kHz]');ax.set_ylabel('$C$ [kbit/s]');ax.legend(loc='upper left');ax.set_xlim(0.1,1000);ax.set_ylim(0.1,2000)
save(fig,'ch07_regimes',params=dict(W=[1,10,100]))
