from figstyle import *
from math import lgamma, log
from matplotlib.colors import LogNorm
n=12; P=np.array([0.5,0.3,0.2]); V=np.array([[0,0],[1,0],[0.5,np.sqrt(3)/2]])
pts=[];ls=[];lp=[]
for a in range(n+1):
    for b in range(n+1-a):
        c=n-a-b; t=np.array([a,b,c]); lT=(lgamma(n+1)-sum(lgamma(x+1) for x in t))/log(2)
        lP=lT+float(t@np.log2(P)); pts.append(t/n@V); ls.append(2**lT); lp.append(2**lP)
pts=np.array(pts); ls=np.array(ls); lp=np.array(lp)
fig,ax=plt.subplots(figsize=(5.0,4.5))
ax.fill([*V[:,0]],[*V[:,1]],fc='none',ec='k',lw=1)
sc=ax.scatter(pts[:,0],pts[:,1],s=6+260*np.sqrt(ls/ls.max()),c=lp,cmap='Reds',norm=LogNorm(1e-4,lp.max()),edgecolors='k',linewidths=0.5)
pp=P@V; ax.plot(*pp,'b*',ms=13,mec='k'); ax.annotate(r'$P$',pp,xytext=(pp[0]+0.05,pp[1]+0.03),color='b',fontsize=12)
ax.text(-0.03,-0.05,r'$\tau=(1,0,0)$',ha='center'); ax.text(1.03,-0.05,r'$(0,1,0)$',ha='center'); ax.text(0.5,0.92,r'$(0,0,1)$',ha='center')
cb=fig.colorbar(sc,ax=ax,shrink=0.7,pad=0.02); cb.set_label(r'$P^n(\mathcal{A}^n(\tau))$')
ax.set_aspect('equal'); ax.axis('off'); fig.tight_layout()
save(fig,'ch02_types',params=dict(n=n,P=P.tolist()))
