from figstyle import *
n=np.array([1,2,4,8.]);nu=8.;p=np.maximum(nu-n,0);x=np.arange(1,5)
fig,ax=plt.subplots(figsize=(4.6,3.2))
ax.bar(x,n,color='0.75',edgecolor='k',label='noise variance $n_i$')
ax.bar(x,p,bottom=n,color='w',edgecolor='r',hatch='//',label='power $P_i=(\\nu-n_i)^+$')
ax.axhline(nu,color='b',ls='--');ax.text(.55,nu+.25,r'water level $\nu=8$',color='b',fontsize=9)
ax.set_xticks(x);ax.set_xlabel('channel $i$');ax.set_ylabel('noise + power');ax.set_ylim(0,10.5);ax.set_xlim(.4,4.6);ax.legend(loc='upper center',bbox_to_anchor=(.5,-.2),ncol=1)
fig.tight_layout();save(fig,'ch09_audit_wf',params=dict(noise=n.tolist(),R=3,nu=nu))
