import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, datetime
plt.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm'})
fig,ax=plt.subplots(1,2,figsize=(9,3.6))
def tree(a,nodes,edges,title):
    for (x,y,lab,kind) in nodes:
        if kind=='int': a.plot(x,y,'o',mfc='w',mec='k',ms=7)
        elif kind=='cw': a.plot(x,y,'s',mfc='c',mec='k',ms=8)
        elif kind=='bad': a.plot(x,y,'s',mfc='c',mec='r',ms=8,mew=2)
        elif kind=='unused': a.plot(x,y,'x',c='0.5',ms=7)
        if lab: a.text(x+0.12,y-0.02,lab,va='center',fontsize=10)
    for (x0,y0,x1,y1,b) in edges:
        a.plot([x0,x1],[y0,y1],'k-',lw=1)
        a.text((x0+x1)/2-0.1*(1 if b=='0' else -1),(y0+y1)/2+0.05,b,color='b',ha='center',fontsize=10)
    a.set_xlim(-0.2,4.6);a.set_ylim(-0.3,3.4);a.axis('off');a.text(0,3.3,title,fontsize=10,va='top')
# left: {0,10,110}
n=[(2,3,'','int'),(1,2,'$a$=0','cw'),(3,2,'','int'),(2,1,'$b$=10','cw'),(4,1,'','int'),(3,0,'$c$=110','cw'),(5,0,'','unused')]
n=[(x*0.8,y,l,k) for x,y,l,k in n]
e=[(2,3,1,2,'0'),(2,3,3,2,'1'),(3,2,2,1,'0'),(3,2,4,1,'1'),(4,1,3,0,'0'),(4,1,5,0,'1')]
e=[(a*0.8,b,c*0.8,d,f) for a,b,c,d,f,in e]
tree(ax[0],n,e,'prefix-free: $\\{0,10,110\\}$')
ax[0].text(2.1,-0.25,'leaves only; no codeword lies above another',fontsize=8,ha='center')
# right: {0,1,01}
n2=[(2,3,'','int'),(1,2,'','bad'),(3,2,'$b$=1','cw'),(0.4,1,'','unused'),(1.6,1,'$c$=01','cw')]
e2=[(2,3,1,2,'0'),(2,3,3,2,'1'),(1,2,0.4,1,'0'),(1,2,1.6,1,'1')]
tree(ax[1],n2,e2,'not prefix-free: $\\{0,1,01\\}$')
ax[1].text(0.75,2.0,'$a$=0',va='center',fontsize=10,ha='right',color='r')
ax[1].text(2.2,-0.25,'$a$=0 is a codeword AND lies on the path to $c$=01',fontsize=8,ha='center')
fig.tight_layout()
fig.savefig('figures/ch08_prefixtree.pdf',metadata={'Title':'ch08 prefix-free vs non-prefix-free code trees','Subject':'script: scripts/fig_audit_ch08_prefixtree.py; created '+datetime.datetime.now().isoformat()+'; params: codes {0,10,110} and {0,1,01}','Creator':'matplotlib'})

