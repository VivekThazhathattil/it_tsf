from figstyle import *
from scipy.stats import chi2
n=10; tau=np.log(4)/0.75; mid=2.5
m=np.linspace(0,8,1000)
p0=n*chi2.pdf(n*m,n); p1=n/4*chi2.pdf(n*m/4,n)
fig,ax=plt.subplots(figsize=(5.4,3.2))
ax.plot(m,p0,'k-',label='$H_0$ ($\\sigma_0^2=1$)'); ax.plot(m,p1,'r--',label='$H_1$ ($\\sigma_1^2=4$)')
ax.axvline(tau,color='b',ls='-.',label='optimal $\\tau=%.3f$'%tau); ax.axvline(mid,color='g',ls=':',label='midpoint $2.5$')
ax.fill_between(m,0,p0,where=m>=tau,color='k',alpha=0.25,lw=0); ax.fill_between(m,0,p1,where=m<=tau,color='r',alpha=0.25,lw=0)
ax.set_xlabel('mean square of the segment, $S/n$'); ax.set_ylabel('probability density'); ax.set_xticks([0,tau,2.5,4,8]); ax.set_xticklabels(['0','1.85','2.5','4','8'])
ax.set_yticks([0,0.5,1.0]); ax.legend(loc='upper right')
save(fig,'ch03_vartest_threshold',params=dict(n=n,tau=tau))
for t in (tau,mid):
    a=chi2.sf(n*t,n); b=chi2.cdf(n*t/4,n); print(t,a,b,(a+b)/2)
