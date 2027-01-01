from figstyle import *
from matplotlib.patches import Rectangle
S=lambda fig,*a,**k:(fig.tight_layout(),save(fig,*a,**k))
fig,ax=plt.subplots(figsize=(3.6,3.6));cols=['r','b','c','m','g'];seen=set()
for i in range(5):
    j=(2*i)%5;cells=[((i+a)%5,(j+b)%5) for a in (0,1) for b in (0,1)]
    assert not (set(cells)&seen);seen|=set(cells)
    for (u,v) in cells: ax.add_patch(Rectangle((u,v),1,1,fc=cols[i],alpha=.3,ec='k',lw=.5))
    ax.plot(i+.5,j+.5,'o',color=cols[i],mec='k',ms=7)
ax.set_xlim(0,5);ax.set_ylim(0,5);ax.set_aspect('equal');ax.set_xticks(np.arange(5)+.5,range(5));ax.set_yticks(np.arange(5)+.5,range(5))
ax.set_xlabel('first symbol $x_1$');ax.set_ylabel('second symbol $x_2$')
for t in range(6): ax.axhline(t,color='0.7',lw=.3);ax.axvline(t,color='0.7',lw=.3)
S(fig,'ch09_typewriter_code',params=dict(code='(i,2i mod 5)',uncovered_cells=25-len(seen)))
