from figstyle import *
from scipy.special import xlogy
hb=lambda p:-(xlogy(p,p)+xlogy(1-p,1-p))/np.log(2)
# 1: -t log t, log 1/t, h(p)
t=np.linspace(1e-4,1,600); p=np.linspace(0,1,601)
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].plot(t,np.log2(1/t),'b',ls=LS[1],label=r'$\log_2(1/t)$'); ax[0].plot(t,-t*np.log2(t),'r',label=r'$-t\log_2 t$')
ax[0].axvline(1/np.e,color='k',ls=':',lw=0.8); ax[0].text(1/np.e+0.02,2.6,r'$t=1/\mathrm{e}$',fontsize=9)
ax[0].set_ylim(0,3.0); ax[0].set_xlim(0,1); ax[0].set_xlabel(r'$t$'); ax[0].set_ylabel('bits'); ax[0].legend(loc='upper right')
ax[1].plot(p,hb(p),'r'); ax[1].plot([0.5],[1],'ko'); 
for q in (0.11,):
    ax[1].plot([q],[hb(q)],'ks',ms=4); ax[1].text(q+0.03,hb(q)-0.08,r'$h_b(0.11)\approx0.5$',fontsize=9)
ax[1].set_xlim(0,1); ax[1].set_ylim(0,1); ax[1].set_xlabel(r'$p$'); ax[1].set_ylabel(r'$h_b(p)$ [bits]')
fig.tight_layout(); save(fig,'ch01_entropy_fn')
# 2: entropy over the 3-symbol simplex
N=200; a,b=np.meshgrid(np.linspace(0,1,N),np.linspace(0,1,N)); m=a+b<=1
p1=a[m];p2=b[m];p3=np.clip(1-p1-p2,0,1)
H=-(xlogy(p1,p1)+xlogy(p2,p2)+xlogy(p3,p3))/np.log(2)
X=p2+0.5*p3*1.0; Xc=p2+0.5*p3; Yc=np.sqrt(3)/2*p3
import matplotlib.tri as mtri
tri=mtri.Triangulation(Xc,Yc)
fig,ax=plt.subplots(figsize=(4.2,3.7))
cs=ax.tricontourf(tri,H,levels=np.linspace(0,np.log2(3),12),cmap='viridis'); cl=ax.tricontour(tri,H,levels=[0.5,1.0,1.4],colors='w',linewidths=0.8)
ax.clabel(cl,fmt='%.1f',fontsize=8)
ax.plot([0,1,0.5,0],[0,0,np.sqrt(3)/2,0],'k',lw=0.8); ax.set_aspect('equal'); ax.axis('off')
ax.text(-0.04,-0.05,r'$P=(1,0,0)$',ha='center',fontsize=8);ax.text(1.04,-0.05,r'$(0,1,0)$',ha='center',fontsize=8);ax.text(0.5,0.9,r'$(0,0,1)$',ha='center',fontsize=8)
ax.plot([0.5],[np.sqrt(3)/6],'w*',ms=8,mec='k')
cb=fig.colorbar(cs,ax=ax,shrink=0.75,pad=0.02); cb.set_label(r'$H(P)$ [bits]'); cb.set_ticks([0,0.5,1,1.5])
save(fig,'ch01_simplex')
# 3: tangent inequality
t=np.linspace(0.05,3.2,400)
fig,ax=plt.subplots(figsize=(4.6,3.1))
ax.plot(t,np.log(t),'r',label=r'$\ln t$'); ax.plot(t,t-1,'b',ls=LS[1],label=r'$t-1$ (tangent at $t=1$)'); ax.plot([1],[0],'ko')
ax.fill_between(t,np.log(t),t-1,color='0.9'); ax.set_xlim(0,3.2); ax.set_ylim(-3,2.2)
ax.set_xlabel(r'$t$'); ax.set_ylabel('value'); ax.legend(loc='lower right'); fig.tight_layout(); save(fig,'ch01_tangent')
# 4: D(P||Q) asymmetry for Bernoulli
def kl(p,q): return xlogy(p,p/q)/np.log(2)+xlogy(1-p,(1-p)/(1-q))/np.log(2)
q=np.linspace(0.005,0.995,500); P0=0.2
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].plot(q,kl(P0,q),'r',label=r'$D(P\|Q)$'); ax[0].plot(q,kl(q,P0),'b',ls=LS[1],label=r'$D(Q\|P)$')
ax[0].plot(q,(q-P0)**2/(2*np.log(2)*P0*(1-P0)),'k',ls=LS[3],label=r'$\frac{(q-p)^2}{2\ln2\,p(1-p)}$')
ax[0].axvline(P0,color='0.5',lw=0.6); ax[0].set_ylim(0,3); ax[0].set_xlim(0,1); ax[0].set_xlabel(r'$q$ ($P=\mathrm{Ber}(0.2)$)'); ax[0].set_ylabel('bits'); ax[0].legend(loc='upper center',fontsize=8)
# Pinsker
pp=np.linspace(0.002,0.998,300); TV=np.abs(pp-P0)
ax[1].plot(TV,kl(P0,pp),'r',label=r'$D(P\|Q)$ vs $\mathrm{TV}$'); tv=np.linspace(0,0.8,100)
ax[1].plot(tv,2*tv**2/np.log(2),'k',ls=LS[1],label=r'Pinsker $2\,\mathrm{TV}^2\log_2\mathrm{e}$'); ax[1].set_xlim(0,0.8); ax[1].set_ylim(0,3)
ax[1].set_xlabel(r'$\mathrm{TV}(P,Q)=|p-q|$'); ax[1].set_ylabel('bits'); ax[1].legend(loc='upper left',fontsize=8)
fig.tight_layout(); save(fig,'ch01_kl_asym')
# 5: infinite entropy example P(k)=C/(k ln^2 k)
K=np.arange(2,10**7,dtype=float); w=1/(K*np.log(K)**2); C=1/(w.sum()+1/np.log(K[-1]))  # tail integral 1/ln N
Pk=C*w; contrib=Pk*np.log2(1/Pk); cs_=np.cumsum(contrib)
idx=np.unique(np.logspace(0,np.log10(len(K)-1),200).astype(int))
fig,ax=plt.subplots(figsize=(4.8,3.0))
ax.semilogx(K[idx],cs_[idx],'r',label=r'$\sum_{k\leq N}P(k)\log_2\frac{1}{P(k)}$'); 
ax.set_xlabel(r'$N$'); ax.set_ylabel('partial sum of entropy [bits]'); ax.legend(loc='upper left'); ax.set_xlim(2,1e7); fig.tight_layout()
save(fig,'ch01_heavytail',params={'Kmax':1e7,'C':C})
print(C,cs_[-1])
