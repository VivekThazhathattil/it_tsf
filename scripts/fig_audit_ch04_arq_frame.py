# ch04 JQ04#9: throughput of stop-and-wait ARQ vs frame length for several bit-error rates
import numpy as np, datetime, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
h=32; ps=[1e-2,1e-3,1e-4]; cols=['k','r','b']; ls=['-','--','-.']
n=np.logspace(np.log10(h+1),4,600)
fig,ax=plt.subplots(figsize=(5.2,3.4))
for p,c,l in zip(ps,cols,ls):
    eta=(1-p)**n*(n-h)/n
    i=np.argmax(eta); ax.plot(n,eta,c+l,lw=1.4,label=f'$p=10^{{{int(np.log10(p))}}}$')
    ax.plot(n[i],eta[i],c+'o',ms=5)
    cap=1+p*np.log2(p)+(1-p)*np.log2(1-p); ax.axhline(cap,color=c,ls=':',lw=0.8)
ax.set_xscale('log'); ax.set_ylim(0,1); ax.set_xlim(h,1e4)
ax.set_xlabel('frame length $n$ (bits)'); ax.set_ylabel(r'throughput $\eta(n)$ (payload bits / sent bits)')
ax.set_xticks([32,100,1000,10000]); ax.set_xticklabels(['32','100','1000','10000'])
ax.set_yticks([0,0.2,0.4,0.6,0.8,1]); ax.legend(frameon=False,loc='upper right',bbox_to_anchor=(1,0.9)); ax.minorticks_off()
fig.tight_layout()
fig.savefig('figures/ch04_arq_frame.pdf',metadata={'Title':'ARQ throughput vs frame length','Subject':'script scripts/fig_audit_ch04_arq_frame.py; created '+datetime.datetime.now().isoformat(timespec='seconds')+'; params h=32, p=1e-2,1e-3,1e-4; dots = optimum, dotted lines = BSC capacity'})

