"""Posterior probability of the positive class for N(0,1) vs N(2,1) at three class priors (ch33, prior shift)."""
import numpy as np, datetime, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"serif","mathtext.fontset":"cm","font.size":10,"axes.linewidth":0.8})
x=np.linspace(-1,5,600);lr=np.exp(2*x-2)
fig,ax=plt.subplots(figsize=(5.2,3.4))
for pi,c,ls in [(0.5,"k","-"),(0.1,"r","--"),(0.02,"b","-.")]:
    o=lr*pi/(1-pi);ax.plot(x,o/(1+o),c=c,ls=ls,label=r"$\pi=%g$"%pi)
    xt=1+0.5*np.log((1-pi)/pi);ax.plot([xt],[0.5],"o",c=c,ms=4)
ax.axhline(0.5,c="c",ls=":",lw=0.8)
ax.set_xlim(-1,5);ax.set_ylim(0,1);ax.set_xticks([-1,0,1,2,3,4,5]);ax.set_yticks([0,0.25,0.5,0.75,1])
ax.set_xlabel(r"score $x$");ax.set_ylabel(r"posterior $\Pr(y=1\,|\,x)$");ax.legend(frameon=False,loc="lower right")
fig.tight_layout()
fig.savefig("figures/ch33_audit_prior.pdf",metadata={"Title":"scripts/fig_audit_ch33_prior.py; created "+datetime.datetime.now().isoformat(timespec="seconds")+"; params: classes N(0,1),N(2,1); priors 0.5,0.1,0.02"})
