import numpy as np, datetime, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
x=np.logspace(1,3,50)  # x/x_ref, 10..1000
flows=[("round jet",0,'k','-'),("plane jet",.5,'r','--'),("mixing layer",1,'b','-.'),("plane wake",0,'c',':'),("round wake",-1/3,'m','-')]
fig,ax=plt.subplots(figsize=(5.2,3.6))
for n,s,c,l in flows:
    y=(x/10)**s*(1.0 if n!="plane wake" else 0.8)*(1.0 if n!="round wake" else 1.25)
    ax.loglog(x,y,color=c,ls=l,lw=1.5,label=r"%s ($\propto x^{%s}$)"%(n,("0" if s==0 else ("1/2" if s==.5 else ("1" if s==1 else "-1/3")))))
ax.set_xlabel(r"$x/x_{\mathrm{ref}}$"); ax.set_ylabel(r"$\mathrm{Re}_{\mathrm{loc}}$ (arbitrary units)")
ax.set_xticks([10,100,1000]); ax.set_xticklabels(["10","100","1000"]); ax.set_yticks([0.1,1,10]); ax.set_yticklabels(["0.1","1","10"])
ax.legend(fontsize=7,frameon=False,loc="upper left")
fig.tight_layout()
fig.savefig("figures/ch10_reloc.pdf",metadata={"Title":"scripts/fig_audit_ch10_reloc.py","Subject":"power-law exponents of local Reynolds number, offsets arbitrary","Creator":"matplotlib "+str(datetime.datetime.now())})
