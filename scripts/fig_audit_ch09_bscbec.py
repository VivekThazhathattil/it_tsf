from figstyle import *
hb=lambda e:np.where((e<=0)|(e>=1),0,-e*np.log2(np.clip(e,1e-300,1))-(1-e)*np.log2(np.clip(1-e,1e-300,1)))
e=np.linspace(0,1,501);fig,ax=plt.subplots()
ax.plot(e,1-e,'r-',label=r'BEC: $1-\varepsilon$ (erasure probability $\varepsilon$)')
ax.plot(e,1-hb(e),'b--',label=r'BSC: $1-h_b(\varepsilon)$ (flip probability $\varepsilon$)')
ax.plot([.11,.11],[1-hb(.11),.89],'k:');ax.plot([.11],[.89],'ro');ax.plot([.11],[1-hb(.11)],'bo')
ax.annotate('gap $0.39$ bit\n at $\\varepsilon=0.11$',(.115,.7),fontsize=9)
ax.set_xlabel(r'$\varepsilon$');ax.set_ylabel('capacity (bit per use)');ax.set_xlim(0,1);ax.set_ylim(0,1.02);ax.legend(loc='upper center',bbox_to_anchor=(.5,-.18),ncol=1)
fig.tight_layout();save(fig,'ch09_audit_bscbec',params=dict(eps_marked=.11))
