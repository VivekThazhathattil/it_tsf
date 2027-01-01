"""Audit figure ch20: natural-frequency (area) picture of the Bayes example, prior 0.3, hit 0.9, false alarm 0.1."""
import numpy as np, datetime, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
plt.rcParams.update({"font.size":10,"axes.linewidth":0.8,"mathtext.fontset":"cm","font.family":"serif"})
pt,hit,fa=0.3,0.9,0.1
fig,ax=plt.subplots(figsize=(6.2,3.6))
def box(x0,w,y0,h,c,t):
    ax.add_patch(Rectangle((x0,y0),w,h,fc=c,ec="k",lw=0.8,alpha=0.35));ax.text(x0+w/2,y0+h/2,t,ha="center",va="center",fontsize=8)
box(0,pt,0,hit,"r","turbulent,\nflagged\n270");box(0,pt,hit,1-hit,"0.7","turb., not flagged 30")
box(pt,1-pt,0,fa,"b","non-turb.,\nflagged 70");box(pt,1-pt,fa,1-fa,"0.7","non-turbulent, not flagged 630")
ax.set_xlim(0,1);ax.set_ylim(0,1);ax.set_xticks([0,0.3,1]);ax.set_yticks([0,0.1,0.9,1])
ax.set_xlabel("fraction of points: turbulent $|$ non-turbulent");ax.set_ylabel("fraction flagged within each class")
ax.annotate("",xy=(1.03,0),xytext=(1.03,0.1),arrowprops=dict(arrowstyle="-",lw=0))
fig.tight_layout()
fig.savefig("../figures/ch20_audit_bayes.pdf",metadata={"Title":"scripts/fig_audit_ch20_bayes.py","Creator":"matplotlib","Subject":f"created {datetime.datetime.now().isoformat(timespec='seconds')}; prior=0.3,hit=0.9,fa=0.1"})
