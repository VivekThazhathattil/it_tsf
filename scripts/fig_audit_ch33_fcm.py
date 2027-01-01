import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np, datetime
plt.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm'})
x=np.arange(7.);xs=np.linspace(0,6,301)
def u1(xv,c,m):
    d=np.abs(xv[:,None]-c[None])+1e-12;return 1/((d[:,:,None]/d[:,None,:])**(2/(m-1))).sum(2)
def fcm(m,c0=(1.,5.)):
    c=np.array(c0)
    for _ in range(3000):
        u=u1(x,c,m);c=(u**m*x[:,None]).sum(0)/(u**m).sum(0)
    return c
fig,ax=plt.subplots(figsize=(6,3.6))
for m,col,ls,mk in [(1.1,'k','-','o'),(2,'r','--','s'),(4,'b','-.','^')]:
    c=fcm(m);ax.plot(xs,u1(xs,c,m)[:,0],color=col,ls=ls,label=f'$m={m}$')
    ax.plot(x,u1(x,c,m)[:,0],mk,color=col,ms=5,mfc='none')
ax.axhline(0.5,color='g',ls=':',lw=1)
ax.set_xlabel('$x$');ax.set_ylabel('membership $u_1$ in the left cluster');ax.set_xlim(0,6);ax.set_ylim(-0.02,1.02)
ax.set_xticks(range(7));ax.set_yticks([0,0.5,1]);ax.legend(frameon=False,loc='center right')
fig.tight_layout()
fig.savefig('figures/ch33_fcm_membership.pdf',metadata={'Title':'ch33 fuzzy c-means membership','Subject':'script: scripts/fig_audit_ch33_fcm.py; created '+datetime.datetime.now().isoformat()+'; params: points 0..6, c=2, m=1.1,2,4, init centres (1,5)','Creator':'matplotlib'})
