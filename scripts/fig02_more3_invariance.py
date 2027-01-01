import numpy as np
from scipy.stats import norm,lognorm
from scipy.integrate import quad
import figstyle as fs, matplotlib.pyplot as plt
mp,sp,mq,sq=0.,1.,1.,2.
Du=(np.log(sq/sp)+(sp**2+(mp-mq)**2)/(2*sq**2)-.5)/np.log(2);print('D in u',Du)
# v=exp(u): lognormal pdfs, integrate in v
fp=lambda v:lognorm.pdf(v,sp,scale=np.exp(mp));fq=lambda v:lognorm.pdf(v,sq,scale=np.exp(mq))
Dexp=quad(lambda v:fp(v)*np.log2(fp(v)/fq(v)),1e-12,1e6,limit=800,points=[1,10,100,1e4])[0];print('D in v=exp(u)',Dexp)
# v=u^2 (not invertible), integrate in w=|u|: pV(w^2)*2w = p(w)+p(-w) ; log-ratio of pV: [p(w)+p(-w)]/[q(w)+q(-w)]
pf=lambda w:norm.pdf(w,mp,sp)+norm.pdf(-w,mp,sp);qf=lambda w:norm.pdf(w,mq,sq)+norm.pdf(-w,mq,sq)
Dsq=quad(lambda w:pf(w)*np.log2(pf(w)/qf(w)),0,12,limit=500)[0];print('D in v=u^2',Dsq)
# v=2u units; h shift
hu=.5*np.log2(2*np.pi*np.e*sp**2);print('h(u)',hu,'h(2u)',hu+1)
print('E log2|u|',quad(lambda u:norm.pdf(u)*np.log2(abs(u)),-40,40,points=[0],limit=500)[0],-(np.euler_gamma+np.log(2))/2/np.log(2))
a=np.linspace(0.4,3,100);Elog=-(np.euler_gamma+np.log(2))/2/np.log(2);hv=hu+np.log2(a)+(a-1)*Elog
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1));u=np.linspace(-8,9,500)
ax[0].plot(u,norm.pdf(u,mp,sp),'k-',label='$P=\\mathcal{N}(0,1)$');ax[0].plot(u,norm.pdf(u,mq,sq),'r--',label='$Q=\\mathcal{N}(1,2^2)$');ax[0].set_xlabel('$u$');ax[0].set_ylabel('PDF');ax[0].legend()
ax[1].plot(a,hv,'b-.',label='$h(v)$ of $P$');ax[1].axhline(Du,color='k',label='$D(P_V\\|Q_V)$, any invertible map');ax[1].plot([2],[Dsq],'rs',label='$D$ for $v=u^2$ (not invertible)')
ax[1].set_xlabel('exponent $a$ in $v=\\mathrm{sgn}(u)|u|^a$');ax[1].set_ylabel('bits');ax[1].set_ylim(0,3.3);ax[1].legend(fontsize=7,loc='upper left')
fig.tight_layout();fs.save(fig,'ch02_more3_invariance',params=dict(mp=mp,sp=sp,mq=mq,sq=sq))
