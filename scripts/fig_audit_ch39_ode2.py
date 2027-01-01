import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np, datetime, math
plt.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm'})
now=datetime.datetime.now().isoformat()
def meta(t,p): return {'Title':t,'Subject':'script: scripts/fig_audit_ch39_ode2.py; created '+now+'; params: '+p,'Creator':'matplotlib'}
# Fig 1: saddle-node bifurcation of ydot=y^2-r
fig,ax=plt.subplots(figsize=(5,3.4))
y=np.linspace(0,2,200);ax.plot(y**2,y,'k--',label='unstable, $y^*=+\\sqrt{r}$')
ax.plot(y**2,-y,'r-',label='stable, $y^*=-\\sqrt{r}$')
ax.plot(0,0,'ko',ms=5)
for r0 in [-1.0,2.5]:
    ax.axvline(r0,color='b',lw=0.6,ls=':')
ax.annotate('',xy=(-1,0.6),xytext=(-1,-0.6),arrowprops=dict(arrowstyle='->',color='b'))
for yy,d in [(-1.9,1),(0,-1),(1.75,1)]:
    ax.annotate('',xy=(2.5,yy+0.35*d),xytext=(2.5,yy-0.35*d),arrowprops=dict(arrowstyle='->',color='b'))
ax.set_xlim(-2,4);ax.set_ylim(-2.2,2.2);ax.set_xticks([-2,0,4]);ax.set_yticks([-2,0,2])
ax.set_xlabel('parameter $r$');ax.set_ylabel('equilibrium $y^*$');ax.legend(frameon=False,loc='upper left',fontsize=8)
fig.tight_layout();fig.savefig('figures/ch39_audit_saddle_node.pdf',metadata=meta('ch39 saddle-node bifurcation diagram','ydot=y^2-r, r in [-2,4]'))
# Fig 2: trace-determinant plane
fig,ax=plt.subplots(figsize=(5.2,3.6))
T=np.linspace(-4,4,400);ax.plot(T,T**2/4,'k-',label='$\\Delta=0$: $\\det A=(\\mathrm{tr}A)^2/4$')
ax.axhline(0,color='r',ls='--',label='$\\det A=0$');ax.axvline(0,color='b',ls=':',label='$\\mathrm{tr}A=0$')
for s,x,yv in [('stable node',-3,0.8),('unstable node',3,0.8),('stable spiral',-2.2,3.6),('unstable spiral',2.2,3.6),("saddle",1.2,-2.2)]:
    ax.text(x,yv,s,ha='center',va='center',fontsize=8)
ax.text(0.1,2.0,'centre\n(line)',ha='left',va='center',fontsize=7)
ax.set_xlim(-4,4);ax.set_ylim(-4,4.5);ax.set_xticks([-4,0,4]);ax.set_yticks([-4,0,4])
ax.set_xlabel('trace $\\mathrm{tr}A=-b/a$');ax.set_ylabel('determinant $\\det A=c/a$');ax.legend(frameon=False,loc='lower right',fontsize=7)
fig.tight_layout();fig.savefig('figures/ch39_audit_trace_det.pdf',metadata=meta('ch39 trace-determinant plane','x in [-4,4]'))
# Fig 3: Picard iterates for y'=y, y(0)=1
fig,ax=plt.subplots(figsize=(5,3.4));x=np.linspace(0,2,200)
ax.plot(x,np.exp(x),'k-',lw=2,label='$\\mathrm{e}^x$')
for n,(c,ls) in zip([1,2,3,4],[('r','--'),('b','-.'),('c',':'),('m','--')]):
    ax.plot(x,sum(x**k/math.factorial(k) for k in range(n+1)),color=c,ls=ls,label='$u_%d$'%n)
ax.set_xlim(0,2);ax.set_ylim(0,8);ax.set_xticks([0,1,2]);ax.set_yticks([0,4,8])
ax.set_xlabel('$x$');ax.set_ylabel('$y$');ax.legend(frameon=False,fontsize=8,loc='upper left')
fig.tight_layout();fig.savefig('figures/ch39_audit_picard_exp.pdf',metadata=meta('ch39 Picard iterates for y\'=y','n=1..4, x in [0,2]'))
