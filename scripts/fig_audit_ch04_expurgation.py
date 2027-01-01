from figstyle import *
e=np.array([0.001,0.001,0.001,0.037]); avg=e.mean(); eps=avg
fig,ax=plt.subplots(figsize=(4.4,2.9))
cols=['b' if v<=2*eps else 'r' for v in e]
for i,v in enumerate(e): ax.bar(i+1,v,color='w',edgecolor=cols[i],hatch='//' if cols[i]=='r' else None,lw=1.4)
ax.axhline(avg,color='k',ls='--',lw=1.1);ax.axhline(2*eps,color='m',ls=':',lw=1.4)
ax.text(0.45,avg+0.0008,r'average error $\epsilon=0.01$',fontsize=8);ax.text(0.45,2*eps+0.0008,r'threshold $2\epsilon=0.02$',fontsize=8,color='m')
ax.set_xticks([1,2,3,4]);ax.set_xlabel('message $w$');ax.set_ylabel(r'error probability $P_{\mathrm{e}}^{(w)}$')
ax.set_ylim(0,0.042);ax.set_yticks([0,0.01,0.02,0.03,0.04])
save(fig,'ch04_audit_expurgation',params=dict(errors=e.tolist()))
