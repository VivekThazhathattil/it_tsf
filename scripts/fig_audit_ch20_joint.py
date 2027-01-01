"""Audit figure ch20: correlated Gaussian (u',v') with quadrants, and uncorrelated-but-dependent Y=X^2."""
import numpy as np, datetime, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":10,"axes.linewidth":0.8,"xtick.direction":"in","ytick.direction":"in","mathtext.fontset":"cm","font.family":"serif"})
rng=np.random.default_rng(3);rho=-0.45;n=3000
z=rng.standard_normal((2,n));u=z[0];v=rho*z[0]+np.sqrt(1-rho**2)*z[1]
fig,ax=plt.subplots(1,2,figsize=(8.4,3.7))
a=ax[0]
a.fill_between([0,4],[0,0],[4,4],color="c",alpha=0.12,lw=0);a.fill_between([-4,0],[-4,-4],[0,0],color="c",alpha=0.12,lw=0)
a.fill_between([-4,0],[0,0],[4,4],color="r",alpha=0.12,lw=0);a.fill_between([0,4],[-4,-4],[0,0],color="r",alpha=0.12,lw=0)
a.plot(u,v,".",color="k",ms=2.5,alpha=0.5)
a.axhline(0,color="k",lw=0.8);a.axvline(0,color="k",lw=0.8)
m=-0.45*np.sqrt(2/np.pi)
a.plot([m],[np.sqrt(2/np.pi)],"b*",ms=11,mec="k",mew=0.5)
a.annotate(r"$\mathrm{E}[u'|v'>0]=-0.36\sigma_u$",(m,np.sqrt(2/np.pi)),(-3.9,2.85),fontsize=8,color="b",arrowprops=dict(arrowstyle="-",color="b",lw=0.7))
for t,x,y in [("Q1",3.1,3.55),("Q2 ejection",-3.9,3.55),("Q3",-3.1,-3.6),("Q4 sweep",1.3,-3.6)]:a.text(x,y,t,fontsize=8)
a.set_xlim(-4,4);a.set_ylim(-4,4);a.set_xticks([-4,-2,0,2,4]);a.set_yticks([-4,-2,0,2,4])
a.set_xlabel(r"$u'/\sigma_u$");a.set_ylabel(r"$v'/\sigma_v$");a.text(-0.12,1.02,"(a)",transform=a.transAxes)
b=ax[1];x=rng.standard_normal(n);y=x**2
b.plot(x,y,".",color="k",ms=2.5,alpha=0.5);xx=np.linspace(-3,3,200);b.plot(xx,xx**2,"r-",lw=1)
b.set_xlim(-3,3);b.set_ylim(0,9);b.set_xticks([-3,0,3]);b.set_yticks([0,3,6,9])
b.set_xlabel(r"$X$");b.set_ylabel(r"$Y=X^2$");b.text(-0.12,1.02,"(b)",transform=b.transAxes)
b.text(0,7.8,r"$\mathrm{Cov}(X,Y)=0$ but $Y$ is fixed by $X$",ha="center",fontsize=8)
fig.tight_layout()
fig.savefig("../figures/ch20_audit_joint.pdf",metadata={"Title":"scripts/fig_audit_ch20_joint.py","Creator":"matplotlib","Subject":f"created {datetime.datetime.now().isoformat(timespec='seconds')}; rho=-0.45, n=3000, seed=3"})
print(np.corrcoef(u,v)[0,1],np.mean(u[v>0]))
