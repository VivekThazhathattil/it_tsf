import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, datetime
plt.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm'})
P=[0.6,0.3,0.1];cw=['01','110','11110'];cols=['k','r','b'];ls=['-','--','-.']
F=[0,0.6,0.9]
fig,ax=plt.subplots(figsize=(7.2,2.6))
for i,(f,p,c) in enumerate(zip(F,P,cw)):
    ax.add_patch(plt.Rectangle((f,1),p,0.8,fc='none',ec=cols[i],ls=ls[i],lw=1.6))
    ax.text(f+p/2,1.4,'symbol %d\n$P=%.1f$'%(i+1,p),ha='center',va='center',fontsize=9)
    s=int(c,2)/2**len(c);w=2**-len(c)
    ax.add_patch(plt.Rectangle((s,0),w,0.8,fc='none',ec=cols[i],ls=ls[i],lw=1.6,hatch=['//','\\\\','xx'][i]))
    ax.text(s+w/2,-0.15,c,ha='center',va='top',fontsize=9,color=cols[i])
    ax.plot([f+p/2]*2,[0.8,1],color=cols[i],ls=':',lw=1)
    ax.plot(f+p/2,1,'o',color=cols[i],ms=4)
ax.text(-0.02,1.4,'pieces\nof $[0,1)$',ha='right',va='center',fontsize=9)
ax.text(-0.02,0.4,'dyadic\nintervals',ha='right',va='center',fontsize=9)
ax.set_xlim(-0.02,1.02);ax.set_ylim(-0.55,2);ax.set_yticks([])
ax.set_xticks([0,0.3,0.6,0.75,0.9,0.95,1]);ax.set_xticklabels(['0','0.3','0.6','0.75','0.9','0.95','1'],fontsize=8)
ax.set_xlabel('position $u$ in the unit interval')
for s in ['top','right','left']:ax.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig('figures/ch01_sfe_intervals.pdf',metadata={'Title':'ch01 Shannon-Fano-Elias intervals for P=(0.6,0.3,0.1)','Subject':'script: scripts/fig_audit_ch01_sfe.py; created '+datetime.datetime.now().isoformat()+'; params: P=(0.6,0.3,0.1), codewords 01,110,11110','Creator':'matplotlib'})
