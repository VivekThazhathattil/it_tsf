"""Audit figure ch20: spectrum S(w)=1+2*rho*cos(w) of the sequence C(0)=1, C(+-1)=rho, else 0; negative for rho>1/2."""
import numpy as np, datetime, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":10,"axes.linewidth":0.8,"mathtext.fontset":"cm","font.family":"serif"})
w=np.linspace(-np.pi,np.pi,400)
fig,ax=plt.subplots(figsize=(5.2,3.4))
for rho,c,ls in ((0.4,"k","-"),(0.5,"r","--"),(0.8,"b","-.")):
    ax.plot(w,1+2*rho*np.cos(w),c=c,ls=ls,label=rf"$\rho={rho}$")
ax.axhline(0,c="c",ls=":",lw=1)
ax.set_xlim(-np.pi,np.pi);ax.set_xticks([-np.pi,0,np.pi]);ax.set_xticklabels([r"$-\pi$","0",r"$\pi$"])
ax.set_yticks([-0.6,0,1,2,2.6]);ax.set_xlabel(r"frequency $\omega$ (rad per sample)");ax.set_ylabel(r"$S(\omega)=1+2\rho\cos\omega$")
ax.legend(frameon=False,loc="lower center",fontsize=9);fig.tight_layout()
fig.savefig("../figures/ch20_audit_toeplitz.pdf",metadata={"Title":"scripts/fig_audit_ch20_toeplitz.py","Creator":"matplotlib","Subject":f"created {datetime.datetime.now().isoformat(timespec='seconds')}; rho=0.4,0.5,0.8"})
fig.savefig("C:/Users/tvivek/AppData/Local/Temp/claude/s/236100131297/scratchpad/toep.png",dpi=80)
