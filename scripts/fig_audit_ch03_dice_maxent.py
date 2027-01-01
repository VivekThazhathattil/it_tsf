from figstyle import *
i=np.arange(1,7); t=0.6296; P=np.exp(t*i); P/=P.sum()
alt=np.array([0.2,0,0,0,0,0.8]); u=np.ones(6)/6
fig,ax=plt.subplots(figsize=(5.2,3.0)); w=0.27
ax.bar(i-w,u,w,color='w',edgecolor='k',hatch='//',label='fair die $U$ (mean $3.5$)')
ax.bar(i,P,w,color='w',edgecolor='r',label=r'$P^*\propto e^{ti}$ (mean $5$, $D=0.61$ bit)')
ax.bar(i+w,alt,w,color='w',edgecolor='b',hatch='..',label='$80$ sixes, $20$ ones (mean $5$, $D=1.86$ bit)')
ax.set_xlabel('number of dots $i$'); ax.set_ylabel('relative frequency'); ax.set_xticks(i); ax.set_yticks([0,0.2,0.4,0.6,0.8]); ax.set_ylim(0,1.0)
ax.legend(loc='upper left',fontsize=7)
save(fig,'ch03_dice_maxent',params=dict(t=t,mean=5))
