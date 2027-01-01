import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np, datetime
plt.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm'})
U,g=1.0,0.5;V=np.linspace(-1.5,3.5,400)
fig,ax=plt.subplots(figsize=(4.6,3.0))
for mu,st,c,l in ((1.0,'k-','k','$\\mu=1$ (absolute)'),(0.3,'r--','r','$\\mu=0.3$ (convective)')):
    ax.plot(V,mu-(V-U)**2/(4*g),st,color=c,label=l)
    for s in (-1,1):
        v=U+s*2*np.sqrt(g*mu);ax.plot(v,0,'o',color=c,ms=4)
ax.axhline(0,color='0.5',lw=0.6);ax.axvline(0,color='b',ls=':',lw=1)
ax.set_xlim(-1.5,3.5);ax.set_ylim(-1,1.1);ax.set_xticks([-1.5,-0.414,0,0.225,1.775,2.414,3.5]);ax.set_xticklabels(['$-1.5$','$-0.41$','0','0.23','1.78','2.41','3.5'],fontsize=7)
ax.set_yticks([-1,0,0.5,1]);ax.set_xlabel('ray speed $V=x/t$');ax.set_ylabel('growth rate $\\sigma(V)$')
ax.legend(frameon=False,fontsize=8,loc='upper right')
fig.tight_layout()
fig.savefig('figures/ch27_glsigma.pdf',metadata={'Title':'ch27 growth rate along rays, Ginzburg-Landau','Subject':'script: scripts/fig_audit_ch27_glsigma.py; created '+datetime.datetime.now().isoformat()+'; params: U=1, gamma=0.5, mu=1 and 0.3','Creator':'matplotlib'})
