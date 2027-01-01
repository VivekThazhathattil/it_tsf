from figstyle import *
from scipy.stats import norm
from scipy.integrate import quad
hb=lambda p:-p*np.log2(p)-(1-p)*np.log2(1-p)
s=np.logspace(-2,np.log10(8),60)
cs=[1-quad(lambda y:norm.pdf(y,np.sqrt(t),1)*np.log2(1+np.exp(-2*np.sqrt(t)*y)),-14,14)[0] for t in s]
ch=[1-hb(norm.sf(np.sqrt(t))) for t in s]
fig,(a1,a2)=plt.subplots(1,2,figsize=(6.8,3.0))
a1.loglog(s,cs,'r-',label='soft decision');a1.loglog(s,ch,'b--',label='hard decision')
a1.loglog(s,s/(2*np.log(2)),'r:',lw=1,label=r'$s/(2\ln2)$');a1.loglog(s,s/(np.pi*np.log(2)),'b:',lw=1,label=r'$s/(\pi\ln2)$')
a1.set_xlabel('$s$');a1.set_ylabel('capacity (bit per use)');a1.set_xlim(.01,8);a1.set_ylim(.004,1.2);a1.legend(fontsize=8)
a2.semilogx(s,np.array(ch)/np.array(cs),'k-');a2.axhline(2/np.pi,color='k',ls=':',lw=1);a2.text(.012,.65,r'$2/\pi=0.637$',fontsize=9)
a2.set_xlabel('$s$');a2.set_ylabel(r'$C_{\rm hard}/C_{\rm soft}$');a2.set_xlim(.01,8);a2.set_ylim(.6,1)
fig.tight_layout();save(fig,'ch09_audit_bpsk',params=dict(s_range=[.01,8]))
