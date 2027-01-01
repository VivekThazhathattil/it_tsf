"""Audit figure ch20: fraction of S=U_k [4^k,2*4^k) inside [1,N] versus N; the natural density of S does not exist."""
import numpy as np, datetime, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":10,"axes.linewidth":0.8,"mathtext.fontset":"cm","font.family":"serif"})
Nmax=4**9
n=np.arange(1,Nmax+1)
k=np.floor(np.log(n)/np.log(4)+1e-12).astype(int)
inS=(n>=4**k)&(n<2*4**k)
frac=np.cumsum(inS)/n
fig,ax=plt.subplots(figsize=(6.2,3.4))
ax.semilogx(n[15:],frac[15:],"k-",lw=1.0)
ax.axhline(2/3,color="r",ls="--",lw=0.8);ax.axhline(1/3,color="b",ls="-.",lw=0.8)
ax.set_xlim(16,Nmax);ax.set_ylim(0.3,0.7)
ax.set_yticks([1/3,0.5,2/3]);ax.set_yticklabels(["1/3","1/2","2/3"]);ax.set_xticks([16,1e3,1e5,Nmax]);ax.set_xticklabels(["16","$10^3$","$10^5$","$4^9$"])
ax.set_xlabel("$N$");ax.set_ylabel("$|S\\cap[1,N]|/N$")
fig.tight_layout()
fig.savefig("../figures/ch20_audit_natdensity.pdf",metadata={"Title":"scripts/fig_audit_ch20_natdensity.py","Creator":"matplotlib","Subject":f"created {datetime.datetime.now().isoformat(timespec='seconds')}; S=union[4^k,2*4^k), Nmax=4^9"})
print(frac[2*4**8-1],frac[4**9-1],frac[2*4**7-1],frac[4**8-1])
