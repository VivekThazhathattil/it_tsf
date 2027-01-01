import numpy as np
from scipy.stats import norm,t
import figstyle as fs, matplotlib.pyplot as plt
nu=3;sc=np.sqrt((nu-2)/nu);A=4.0;k=norm.isf(1e-3);print('k',k,'Pd gauss',norm.sf(k-A))
pf=t.sf(k/sc,nu);pdt=t.sf((k-A)/sc,nu);print('t3 Pfa',pf,'Pd',pdt,'ratio',pf/1e-3)
rng=np.random.default_rng(4)
for n in (1,10,100):
    m=2_000_000 if n<100 else 600_000;x=sc*rng.standard_t(nu,(m,n)).mean(1)*np.sqrt(n)  # standardised mean
    kk=norm.isf(1e-3);print(n,'standardised-mean exceedance prob',(x>kk).mean())
# ROC single sample
th=np.linspace(-3,12,3000);fg=norm.sf(th);dg=norm.sf(th-A);ft=t.sf(th/sc,nu);dt=t.sf((th-A)/sc,nu)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].loglog(fg,dg,'k-',label='Gaussian noise');ax[0].loglog(ft,dt,'r--',label='Student-$t_3$ noise');ax[0].loglog([1e-3],[norm.sf(k-A)],'ko',mfc='none');ax[0].loglog([pf],[pdt],'rs',mfc='none')
ax[0].set_xlim(1e-6,1);ax[0].set_ylim(1e-2,1);ax[0].set_xlabel('false-alarm probability');ax[0].set_ylabel('detection probability');ax[0].legend(fontsize=8,loc='lower right')
x=np.linspace(-8,8,800);ax[1].semilogy(x,norm.pdf(x),'k-',label='Gaussian');ax[1].semilogy(x,t.pdf(x/sc,nu)/sc,'r--',label='$t_3$ (same variance)');ax[1].axvline(k,color='b',ls='-.');ax[1].set_ylim(1e-8,1);ax[1].set_xlabel('$x/\\sigma$');ax[1].set_ylabel('noise PDF');ax[1].legend(fontsize=8)
fig.tight_layout();fs.save(fig,'ch03_more3_mismatch',params=dict(A=A,nu=nu))
