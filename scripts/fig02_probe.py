from figstyle import *
rng=np.random.default_rng(11)
p,q=0.1,0.3; n=100; pi1=p/(p+q)
x=np.empty(n,int); x[0]=rng.random()<pi1
for i in range(1,n): x[i]=(rng.random()<(1-q if x[i-1] else p))
y=(rng.random(n)<pi1).astype(int)
sw=lambda s:int(np.sum(s[1:]!=s[:-1]))
fig,ax=plt.subplots(2,1,figsize=(6.4,3.8),sharex=False)
for a,s,c,l in zip(ax,[x,y],'rb',['(a) sticky (Markov) record','(b) memoryless record, same fraction of "fast"']):
    a.step(np.arange(1,n+1),s,where='mid',color=c); a.set_yticks([0,1]); a.set_yticklabels(['slow','fast']); a.set_ylim(-0.2,1.2)
    a.set_xlabel('sample index $i$'); a.set_xlim(1,n)
ax[0].set_ylabel('state $X_i$'); ax[1].set_ylabel('state $X_i$')
fig.tight_layout(); save(fig,'ch02_probe',params=dict(p=p,q=q,n=n,seed=11)); print(sw(x),sw(y),x.mean(),y.mean())
