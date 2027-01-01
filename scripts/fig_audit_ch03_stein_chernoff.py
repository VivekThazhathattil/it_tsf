from figstyle import *
from scipy.stats import norm
# sample mean in units of sigma/sqrt(n); separation d*sqrt(n)=4 standard errors
sep=4.0; z=np.linspace(-4,8,1200)
fig,axs=plt.subplots(1,2,figsize=(7.4,2.9),sharey=True)
for ax,(t,lab) in zip(axs,[(norm.isf(0.05),'Stein: threshold $t=1.645$ ($P_{\\rm FA}=5\\%$ fixed)'),(sep/2,'Chernoff: midpoint threshold (equal errors)')]):
    ax.plot(z,norm.pdf(z),'k-',label='$H_0$'); ax.plot(z,norm.pdf(z,sep),'r--',label='$H_1$')
    ax.fill_between(z,0,norm.pdf(z,sep),where=z<=t,color='r',alpha=0.25,lw=0)
    ax.fill_between(z,0,norm.pdf(z),where=z>=t,color='k',alpha=0.25,lw=0)
    ax.axvline(t,color='b',ls='-.'); ax.set_title(lab,fontsize=9)
    ax.set_xlabel('sample mean $\\bar X$ in units of $\\sigma/\\sqrt{n}$'); ax.set_xticks([-4,0,4,8])
    ax.annotate('',xy=(sep,0.05),xytext=(t,0.05),arrowprops=dict(arrowstyle='<->',color='b',lw=0.9))
    ax.text((sep+t)/2,0.07,'$%.2f$'%(sep-t),color='b',ha='center',fontsize=8)
    print(lab,t,norm.sf(t),norm.cdf(t-sep))
axs[0].set_ylabel('probability density'); axs[0].set_yticks([0,0.2,0.4]); axs[0].legend(loc='upper right')
save(fig,'ch03_stein_chernoff',params=dict(sep_in_standard_errors=sep,alpha_stein=0.05))
