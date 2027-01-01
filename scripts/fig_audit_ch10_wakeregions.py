"""Audit figure ch10: cylinder wake, near/intermediate/far regions; far-wake laws with typical constants."""
from figstyle import *
th=0.6; A,B=1.63,0.29   # theta/D, U_s/U_inf=A sqrt(theta/x), b=B sqrt(theta x)
x=np.logspace(0,3,400); xf=x[x>=30]
Us=A*np.sqrt(th/xf); b=B*np.sqrt(th*xf)/1.0
fig,ax=plt.subplots(figsize=(5.4,3.4))
ax.axvspan(1,5,color='0.88'); ax.axvspan(5,30,color='0.94')
ax.loglog(xf,Us,'k-',label=r'$U_s/U_\infty=1.63\,(\theta/x)^{1/2}$'); ax.loglog(xf,b/10,'r--',label=r'$b/(10D)$, $b=0.29\,(\theta x)^{1/2}$')
xn=x[x<=30]; ax.loglog(xn,A*np.sqrt(th/xn),'k:',lw=0.9); ax.loglog(xn,B*np.sqrt(th*xn)/10,'r:',lw=0.9)
ax.set_xlim(1,1000); ax.set_ylim(0.03,1.2); ax.set_xticks([1,10,100,1000]); ax.set_xticklabels(['1','10','100','1000']); ax.set_yticks([0.1,1]); ax.set_yticklabels(['0.1','1'])
ax.text(1.2,0.045,'near\nwake',fontsize=8.5); ax.text(8,0.045,'intermediate',fontsize=8.5); ax.text(100,0.045,'far wake',fontsize=8.5)
ax.text(1.2,0.12,'dotted: law not valid',fontsize=8,color='gray'); ax.set_xlabel(r'$x/D$'); ax.set_ylabel(r'$U_s/U_\infty$ ,  $b/(10D)$'); ax.legend(loc='upper right')
save(fig,'ch10_audit_wakeregions',params=dict(theta_over_D=th,A=A,B=B,note='law valid only in the far wake; region borders approximate'))
