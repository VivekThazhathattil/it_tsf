import numpy as np
from scipy.stats import norm
from scipy.integrate import quad
import figstyle as fs, matplotlib.pyplot as plt
Dg=lambda m1,s1,m2,s2:(np.log(s2/s1)+(s1**2+(m1-m2)**2)/(2*s2**2)-.5)/np.log(2)
m1,s1,m2,s2=10.,.5,10.3,.65
print('D(P||Q)',Dg(m1,s1,m2,s2),'D(Q||P)',Dg(m2,s2,m1,s1))
f=lambda x:norm.pdf(x,m1,s1)*np.log2(norm.pdf(x,m1,s1)/norm.pdf(x,m2,s2))
print('quad',quad(f,5,15,limit=200)[0],'mean part',(m1-m2)**2/(2*s2**2)/np.log(2),'var part',(np.log(s2/s1)+s1**2/(2*s2**2)-.5)/np.log(2))
print('N for 1e-3',np.log2(1e3)/Dg(m1,s1,m2,s2))
x=np.linspace(8.5,12,600);fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].plot(x,norm.pdf(x,m1,s1),'k-',label='$P=\\mathcal{N}(10,0.5^2)$');ax[0].plot(x,norm.pdf(x,m2,s2),'r--',label='$Q=\\mathcal{N}(10.3,0.65^2)$');ax[0].plot(x,f(x),'b-.',label='integrand $p\\log_2(p/q)$');ax[0].axhline(0,color='0.6',lw=.5)
ax[0].set_xlabel('velocity $u$ (m/s)');ax[0].set_ylabel('PDF (s/m) and integrand');ax[0].legend(fontsize=8,loc='upper left')
rr=np.linspace(0.5,2,200)
for dm,c,ls in zip((0,0.5,1,2),'kbrc',['-','--','-.',':']):ax[1].plot(rr,Dg(0,1,dm,rr),color=c,ls=ls,label=r'$|\mu_1-\mu_2|/\sigma_1=%g$'%dm)
ax[1].set_xlabel('$\\sigma_2/\\sigma_1$');ax[1].set_ylabel('$D(P\\|Q)$ (bits)');ax[1].legend(fontsize=8);ax[1].set_ylim(0,1.5)
fig.tight_layout();fs.save(fig,'ch02_more3_gaussd',params=dict(m1=m1,s1=s1,m2=m2,s2=s2))
