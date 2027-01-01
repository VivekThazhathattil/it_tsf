from figstyle import *
S=np.array([0.4,0.8,1.3,0.9,1.6,1.2,1.7]); n=np.arange(1,8); thr=1.5
fig,ax=plt.subplots(figsize=(5.2,3.0))
ax.plot(n,S,'k-o',ms=4,label='running log-likelihood ratio $L_n$')
ax.axhline(thr,color='b',ls='-.',label='threshold $1.5$')
ax.plot([5],[S[4]],'ro',ms=9,mfc='none',mew=1.4); ax.annotate('$T=\\inf S=5$\n(first crossing: stop)',(5,S[4]),(2.0,2.0),arrowprops=dict(arrowstyle='->',color='r'),color='r')
ax.plot([7],[S[6]],'gs',ms=8,mfc='none',mew=1.4); ax.annotate('$\\sup S=7$ (needs the\nfuture: not a stopping time)',(7,S[6]),(4.8,0.7),arrowprops=dict(arrowstyle='->',color='g'),color='g')
ax.set_xlabel('sample number $n$'); ax.set_ylabel("$L_n$"); ax.set_xticks(range(1,8)); ax.set_yticks([0,0.5,1.0,1.5,2.0]); ax.set_ylim(0,2.4)
ax.legend(loc='lower left')
save(fig,'ch03_stopping_time',params=dict(S=S.tolist(),threshold=thr))
