"""ch30 more3: hierarchy of length scales in an air boundary layer (U=10 m/s, x=3 m, nu=1.5e-5)."""
from figstyle import *
nu=1.5e-5;U=10.;x=3.;Rex=U*x/nu;Cf=0.0576*Rex**-0.2;ut=U*np.sqrt(Cf/2);d=0.37*x*Rex**-0.2;lv=nu/ut
items=[(r'$\nu/u_\tau$',lv),(r'hot wire $l^+=20$',20*lv),(r'streak spacing $100\nu/u_\tau$',100*lv),(r'streak length $1000\nu/u_\tau$',1000*lv),
 (r'log layer top $0.15\delta$',0.15*d),(r'$\delta$',d),(r'VLSM $6\delta$',6*d)]
fig,ax=plt.subplots(figsize=(6,3.2))
for i,(n,v) in enumerate(items):
    ax.plot([v],[i],'o',color=['k','r','b','c','m','g','k'][i]);ax.text(v*1.25,i,r'%s = %.3g mm'%(n,v*1e3),va='center',fontsize=8)
ax.set_xscale('log');ax.set_yticks([]);ax.set_xlim(2e-5,20);ax.set_ylim(-0.7,6.7);ax.set_xlabel('length (m)')
fig.tight_layout();save(fig,'ch30_more3_scales',params=dict(nu=nu,U=U,x=x,ut=ut,delta=d))
print(ut,d)
