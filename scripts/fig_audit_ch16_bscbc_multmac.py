import numpy as np, datetime, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":10,"axes.linewidth":0.8,"xtick.direction":"in","ytick.direction":"in","xtick.top":True,"ytick.right":True})
h=lambda x:np.where((x<=0)|(x>=1),0.0,-x*np.log2(np.clip(x,1e-300,1))-(1-x)*np.log2(np.clip(1-x,1e-300,1)))
st=lambda a,b:a*(1-b)+(1-a)*b
now=datetime.datetime.now().isoformat(timespec="seconds")
# (1) degraded BSC broadcast channel, alpha1=alpha2=0.1
a1=a2=0.1;be=np.linspace(0,0.5,501);g=st(be,a1)
R1=h(g)-h(a1);R2=1-h(st(g,a2));C1=1-h(a1);C2=1-h(st(a1,a2))
fig,ax=plt.subplots(figsize=(5.0,4.0))
ax.fill(np.r_[R1,C1,0],np.r_[R2,0,0],color="0.88",ec="none")
ax.plot(R1,R2,"k-",lw=1.5,label="superposition (capacity)")
ax.plot([0,C1],[C2,0],"r--",lw=1.3,label="time sharing")
for b in(0.05,0.1,0.2,0.3):
    gg=st(b,a1);ax.plot(h(gg)-h(a1),1-h(st(gg,a2)),"bo",ms=5,mfc="none")
ax.set_xlabel(r"$R_1$ (bit/use)");ax.set_ylabel(r"$R_2$ (bit/use)")
ax.set_xlim(0,0.55);ax.set_ylim(0,0.35)
ax.set_xticks([0,0.1,0.2,0.3,0.4,round(C1,3)]);ax.set_yticks([0,0.1,0.2,round(C2,3)])
ax.tick_params(axis="x",labelsize=8)
ax.legend(loc="upper right",frameon=False,fontsize=8)
meta={"Title":"ch16 BSC degraded broadcast","Subject":"script=scripts/fig_audit_ch16_bscbc_multmac.py; created=%s; params: alpha1=alpha2=0.1, beta in [0,0.5] (circles beta=0.05,0.1,0.2,0.3)"%now}
fig.tight_layout();fig.savefig("figures/ch16_bscbc.pdf",metadata=meta);fig.savefig("figures/_v_ch16_bscbc.png",dpi=100);plt.close(fig)
# (2) multiplicative MAC Y=X1*X2, X1 in {0,1}, X2 in {1,2,3}
p=np.linspace(0.5,1,501);L3=np.log2(3)
r1=h(p);r2=p*L3
fig,ax=plt.subplots(figsize=(5.0,4.0))
# region: boundary from (0,L3) along curve (p=1 -> p=0.5) then down to (1,0)
Xp=np.r_[0,r1[::-1],1,0];Yp=np.r_[L3,r2[::-1],0,0]
ax.fill(Xp,Yp,color="0.88",ec="none");ax.plot(np.r_[r1[::-1],1],np.r_[r2[::-1],0],"k-",lw=1.5)
ax.plot([0,0],[0,L3],"k-",lw=1.5);ax.plot([0,1],[0,0],"k-",lw=1.5)
pm=0.75;ax.plot(h(np.array(pm)),pm*L3,"rs",ms=6)
ax.annotate(r"max sum rate: $(0.811,1.189)$, $p=3/4$",(h(np.array(pm)),pm*L3),(0.12,0.45),fontsize=8,arrowprops=dict(arrowstyle="-",lw=0.6))
ax.set_xlabel(r"$R_1$ (bit/use)");ax.set_ylabel(r"$R_2$ (bit/use)")
ax.set_xlim(0,1.1);ax.set_ylim(0,1.8)
ax.set_xticks([0,0.5,0.811,1]);ax.set_yticks([0,0.5,0.792,1,1.189,1.585]);ax.tick_params(labelsize=8)
meta={"Title":"ch16 multiplicative MAC","Subject":"script=scripts/fig_audit_ch16_bscbc_multmac.py; created=%s; params: p=P(X1=1) in [0.5,1], uniform X2 on {1,2,3}"%now}
fig.tight_layout();fig.savefig("figures/ch16_multmac.pdf",metadata=meta);fig.savefig("figures/_v_ch16_multmac.png",dpi=100)
