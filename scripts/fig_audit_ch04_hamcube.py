from figstyle import *
import itertools
fig=plt.figure(figsize=(4.6,4.3)); ax=fig.add_subplot(111,projection='3d')
V=list(itertools.product([0,1],repeat=3))
for u in V:
    for v in V:
        if sum(a!=b for a,b in zip(u,v))==1 and u<v: ax.plot(*zip(u,v),color='0.55',lw=0.9)
for v in V:
    maj=int(sum(v)>=2); col='r' if maj else 'b'; cw=v in [(0,0,0),(1,1,1)]
    ax.scatter(*v,s=120 if cw else 45,c=col,marker='s' if cw else 'o',edgecolors='k',zorder=5)
    ax.text(v[0]+0.07,v[1]+0.07,v[2]+0.07,''.join(map(str,v)),fontsize=8)
ax.set_xlabel(r'bit 1');ax.set_ylabel(r'bit 2');ax.set_zlabel(r'bit 3')
for s in ('x','y','z'): getattr(ax,'set_%sticks'%s)([0,1])
ax.view_init(22,-58)
ax.scatter([],[],c='b',edgecolors='k',s=45,label=r'decoded as $0$ (majority of zeros)');ax.scatter([],[],c='r',edgecolors='k',s=45,label=r'decoded as $1$')
ax.scatter([],[],c='w',marker='s',edgecolors='k',s=80,label='codewords $000$, $111$')
ax.set_zlabel('bit 3',labelpad=2);ax.tick_params(pad=0);fig.legend(loc='lower center',ncol=1,fontsize=7.5,bbox_to_anchor=(0.5,-0.02))
save(fig,'ch04_audit_hamcube',params=dict(n=3,code='repetition (3,1)'))
