import numpy as np, math, matplotlib.pyplot as plt, figstyle as fs
rng=np.random.default_rng(6); x=np.r_[rng.normal(0,1,200),rng.normal(2,1,150),rng.normal(-1,1,250),rng.normal(.5,1,100)]; n=len(x)
def cost(cs,cs2,i,j): m=j-i; s=cs[j]-cs[i]; return cs2[j]-cs2[i]-s*s/m
cs=np.r_[0,np.cumsum(x)]; cs2=np.r_[0,np.cumsum(x*x)]
def op(pen):
    F=np.full(n+1,np.inf); F[0]=-pen; last=np.zeros(n+1,int)
    for t in range(2,n+1):
        v=[F[s]+cost(cs,cs2,s,t)+pen for s in range(0,t-1)]; F[t]=min(v); last[t]=int(np.argmin(v))
    c=[];t=n
    while t>0: t=last[t]; c.append(t)
    return sorted(c)[1:]
cp=op(2*math.log(n)); b=[0]+cp+[n]
# one-sided CUSUM with reference at the first-segment mean 0, k=1 (delta=2): alarms after the first shift
S=0;Sv=[]
for v in x: S=max(0,S+v-1.0); Sv.append(S)
fig,ax=plt.subplots(2,1,figsize=(5.4,4.0),sharex=True)
ax[0].plot(x,'k',lw=.6)
for i in range(len(b)-1): ax[0].hlines(x[b[i]:b[i+1]].mean(),b[i],b[i+1],color='r',lw=1.8)
for c in cp: ax[0].axvline(c,color='b',ls='--',lw=.9)
ax[0].set_ylabel('$x_t$'); ax[1].plot(Sv,'k'); ax[1].axhline(5,color='r',ls='--'); ax[1].set_ylabel('CUSUM $S_t$'); ax[1].set_xlabel('$t$')
ax[1].text(.98,.9,r'threshold $h=5$',transform=ax[1].transAxes,ha='right',va='top',color='r')
fig.tight_layout(); fs.save(fig,'ch33_ml_changepoint',params=dict(seed=6,penalty='2 ln n',cps=cp))
