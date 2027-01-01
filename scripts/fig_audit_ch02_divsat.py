"""ch02 audit: KL, TV, JS and W1 for two unit-variance Gaussians versus their separation m."""
from figstyle import *
from scipy import stats, integrate
m=np.linspace(0,6,121)
def js(mm):
    f=lambda x:stats.norm.pdf(x,0,1); g=lambda x:stats.norm.pdf(x,mm,1)
    def t(a,b):
        return integrate.quad(lambda x:a(x)*np.log(2*a(x)/(a(x)+b(x))) if a(x)>1e-300 else 0,-12,mm+12,limit=300)[0]
    return 0.5*t(f,g)+0.5*t(g,f)
KL=m**2/2; TV=2*stats.norm.cdf(m/2)-1; JS=np.array([js(x) for x in m]); W1=m
fig,ax=plt.subplots(figsize=(4.8,3.2))
ax.plot(m,W1,'k-',label=r'$W_1=m$'); ax.plot(m,KL,'r--',label=r'KL$=m^2/2$ [nat]')
ax.plot(m,TV,'b-.',label='TV'); ax.plot(m,JS,'c:',label='JS [nat]')
ax.axhline(np.log(2),color='m',lw=0.7,ls=(0,(1,1)))
ax.text(4.0,np.log(2)+0.1,r'$\ln2$',color='m')
ax.set_xlim(0,6); ax.set_ylim(0,3); ax.set_xticks(range(7)); ax.set_yticks([0,1,2,3])
ax.set_xlabel(r'shift $m/\sigma$ of the second Gaussian'); ax.set_ylabel('distance between $P$ and $Q$')
ax.legend(loc='upper left',fontsize=8)
fig.tight_layout(); print(save(fig,'ch02_div_saturation',params=dict(sigma=1)))
