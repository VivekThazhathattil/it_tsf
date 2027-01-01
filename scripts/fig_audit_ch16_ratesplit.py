import numpy as np, datetime, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":10,"axes.linewidth":0.8,"xtick.direction":"in","ytick.direction":"in","xtick.top":True,"ytick.right":True})
C=lambda x:0.5*np.log2(1+x)
s1,s2=10.0,4.0
a,b,c=C(s1),C(s2),C(s1+s2)
q=np.linspace(0,1,401)            # fraction of P1 given to the virtual user decoded first
P1a=q*s1;P1b=(1-q)*s1             # user 1 split in 1' (first) and 1'' (last); decoding order 1',2,1''
R1=C(P1a/(1+s2+P1b))+C(P1b);R2=C(s2/(1+P1b))
fig,ax=plt.subplots(figsize=(5.2,4.2))
ax.fill([0,a,a,c-b,0],[0,0,c-a,b,b],color="0.88",ec="k",lw=1.0)
ax.plot(R1,R2,"r--",lw=1.6,label=r"rate splitting, $P_1'+P_1''=P_1$")
for qq,m in zip([0,0.25,0.5,0.75,1],["s","o","^","D","v"]):
    i=int(round(qq*400));ax.plot(R1[i],R2[i],m,color="b",ms=6,mfc="none",mew=1.2)
ax.annotate(r"$P_1'=0$: order $2\to1$ (A)",(R1[0],R2[0]),(1.0,0.06),fontsize=8,arrowprops=dict(arrowstyle="-",lw=0.6))
ax.annotate(r"$P_1'=P_1$: order $1\to2$ (B)",(R1[-1],R2[-1]),(0.05,1.25),fontsize=8,arrowprops=dict(arrowstyle="-",lw=0.6))
ax.set_xlabel(r"$R_1$ (bit/use)");ax.set_ylabel(r"$R_2$ (bit/use)")
ax.set_xlim(0,2.0);ax.set_ylim(0,1.4)
ax.set_xticks([0,0.5,1,1.5,round(a,2)]);ax.set_yticks([0,0.5,1,round(b,2)])
ax.legend(loc="upper right",frameon=False,fontsize=8)
meta={"Title":"ch16 rate splitting","Subject":"script=scripts/fig_audit_ch16_ratesplit.py; created=%s; params: P1/N=10,P2/N=4, decoding order 1',2,1''"%datetime.datetime.now().isoformat(timespec="seconds")}
fig.tight_layout();fig.savefig("figures/ch16_ratesplit.pdf",metadata=meta);fig.savefig("figures/_v_ch16_ratesplit.png",dpi=110)
print(np.ptp(R1+R2),R1[0],R2[0],R1[-1],R2[-1],c)
