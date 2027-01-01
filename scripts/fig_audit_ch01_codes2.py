import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, datetime
plt.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm'})
now=datetime.datetime.now().isoformat()
# Figure 1: dyadic intervals of the canonical code, lengths 2,2,2,3,4,4
cw=['00','01','10','110','1110','1111'];cols=['k','r','b','c','m','g']
fig,ax=plt.subplots(figsize=(7,2.8))
for i,c in enumerate(cw):
    s=int(c,2)/2**len(c);w=2**-len(c);y=len(cw)-1-i
    ax.barh(y,w,left=s,height=0.6,color='none',edgecolor=cols[i],lw=1.5,hatch=['//','\\\\','xx','..','++','oo'][i])
    ax.text(s+w/2 if w>0.1 else s+w+0.01,y,c,ha='center' if w>0.1 else 'left',va='center',fontsize=9,bbox=dict(fc='w',ec='none',pad=1) if w>0.1 else None)
ax.set_xlim(0,1);ax.set_ylim(-0.6,5.6);ax.set_yticks([]);ax.set_xticks([0,0.25,0.5,0.75,0.875,0.9375,1]);ax.set_xticklabels(['0','1/4','1/2','3/4','7/8','15/16','1'],fontsize=8)
ax.set_xlabel('position in the unit interval $[0,1)$')
for s in ['top','right','left']:ax.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig('figures/ch01_canonical_intervals.pdf',metadata={'Title':'ch01 canonical code as non-overlapping dyadic intervals','Subject':'script: scripts/fig_audit_ch01_codes2.py; created '+now+'; params: lengths 2,2,2,3,4,4','Creator':'matplotlib'})
# Figure 2: Tunstall tree k=3, p(1)=0.1
p=0.1
fig,ax=plt.subplots(figsize=(7.5,2.2))
leaves=[];
def node(x,y,pr,w,expanded_order):
    pass
# build tree by always expanding most probable leaf, 6 expansions
import heapq
tree={'':1.0};leaf={'0':0.9,'1':0.1};order=[]
edges=[('','0'),('','1')]
for step in range(6):
    w=max(leaf,key=leaf.get);q=leaf.pop(w);order.append((w,q))
    leaf[w+'0']=q*(1-p);leaf[w+'1']=q*p;edges+=[(w,w+'0'),(w,w+'1')]
allnodes=['']+sorted({b for a,b in edges},key=lambda s:(len(s),s))
# layout: depth -> y; spine along zeros
pos={'':(0,0)}
for w in sorted(allnodes,key=len):
    if w=='':continue
    par=w[:-1];x0,y0=pos[par]
    if w[-1]=='0':pos[w]=(x0+1,y0)
    else:pos[w]=(x0+1,y0-1.0 if par==par.strip('1') and set(par)<={'0'} else y0-1)
# place 1-children below parent, shifted
pos={'':(0,0)}
for w in sorted(allnodes,key=len):
    if w=='':continue
    par=w[:-1];x0,y0=pos[par]
    pos[w]=(x0+1,y0) if w[-1]=='0' else (x0+0.9,y0-0.8)
pr={'':1.0};
for w in sorted(allnodes,key=len):
    if w:pr[w]=pr[w[:-1]]*((1-p) if w[-1]=='0' else p)
for a,b in edges:
    ax.plot([pos[a][0],pos[b][0]],[pos[a][1],pos[b][1]],'k-',lw=1,zorder=1)
    ax.text((pos[a][0]+pos[b][0])/2,(pos[a][1]+pos[b][1])/2+(0.1 if b[-1]=='0' else 0.0),b[-1],color='b',fontsize=8,ha='center' if b[-1]=='0' else 'right')
internal={a for a,b in edges}
for w in allnodes:
    x,y=pos[w]
    if w in internal:
        ax.plot(x,y,'o',mfc='w',mec='k',ms=6,zorder=2)
        ax.text(x,y+0.28,f'{pr[w]:.3f}',ha='center',fontsize=7,color='r')
    else:
        ax.plot(x,y,'s',mfc='c',mec='k',ms=7,zorder=2)
        ax.text(x+0.08,y-0.22,f'{w}',fontsize=7,ha='left');ax.text(x+0.08,y-0.42,f'{pr[w]:.3f}',fontsize=7,ha='left',color='r')
ax.set_xlim(-0.5,8.6);ax.set_ylim(-1.7,0.8);ax.axis('off')
fig.tight_layout()
fig.savefig('figures/ch01_tunstall_tree.pdf',metadata={'Title':'ch01 Tunstall parse tree k=3','Subject':'script: scripts/fig_audit_ch01_codes2.py; created '+now+'; params: p(1)=0.1, 2^3 phrases','Creator':'matplotlib'})
