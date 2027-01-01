from figstyle import *
S=lambda fig,*a,**k:(fig.tight_layout(),save(fig,*a,**k))
from scipy.stats import norm
hb=lambda p: np.where((p<=0)|(p>=1),0,-p*np.log2(np.clip(p,1e-300,1))-(1-p)*np.log2(np.clip(1-p,1e-300,1)))
# (a) Ber(1/2): Hamming vs one-sided infinite distortion ; convexity chord
fig,ax=plt.subplots(figsize=(5.2,3.3));D=np.linspace(0,.5,400)
ax.plot(D,1-hb(D),'k--',label=r'Hamming: $1-h_b(D)$')
Dm=np.linspace(0,.5,400);ax.plot(Dm,1-(.5+Dm)*hb(2*Dm/(1+2*Dm)),'r-',label=r'$d(0,1)=\infty$ (Q392)')
ax.plot([0.1,0.4],[1-hb(.1),1-hb(.4)],'b:',label='chord (convexity)')
ax.set_xlabel('$D$');ax.set_ylabel('$R(D)$ (bit)');ax.set_xlim(0,.5);ax.set_ylim(0,1);ax.legend()
S(fig,'ch09_rd_binary')
# (b),(c)
fig,(a1,a2)=plt.subplots(1,2,figsize=(6.8,3.0))
for m,c,l in zip([2,4,8],'rbk',LS):
    Dm=np.linspace(0,1-1/m,400);a1.plot(Dm,np.log2(m)-hb(Dm)-Dm*np.log2(m-1),c,ls=l,label='$m=%d$'%m)
    a1.plot([1-1/m,1],[0,0],c,ls=l)
a1.set_xlabel('$D$');a1.set_ylabel('$R(D)$ (bit)');a1.set_xlim(0,1);a1.set_ylim(0,3);a1.legend()
for p,c,l in zip([.5,.2,.05],'rbk',LS):
    pm=min(p,1-p);Dd=np.linspace(0,1,500);R=np.where(Dd<=2*pm,hb(p)-Dd,hb(p)-Dd*hb(np.minimum(pm/np.maximum(Dd,1e-9),1)))
    a2.plot(Dd,R,c,ls=l,label='$p=%g$'%p)
a2.set_xlabel('$D$');a2.set_ylabel('$R(D)$ (bit)');a2.set_xlim(0,1);a2.set_ylim(0,1);a2.legend()
S(fig,'ch09_rd_more')
# quantizers
def lloyd(L,mu,it):
    Ds=[]
    for _ in range(it):
        b=np.r_[-np.inf,(mu[1:]+mu[:-1])/2,np.inf]
        mu=(norm.pdf(b[:-1])-norm.pdf(b[1:]))/(norm.cdf(b[1:])-norm.cdf(b[:-1]))
        b=np.r_[-np.inf,(mu[1:]+mu[:-1])/2,np.inf]
        Ds.append(1-np.sum((norm.pdf(b[:-1])-norm.pdf(b[1:]))*mu))
    return mu,b,np.array(Ds)
fig,(a1,a2,a3)=plt.subplots(1,3,figsize=(7.4,2.8))
x=np.linspace(-3.5,3.5,400);a1.plot(x,norm.pdf(x),'k-');mu,b,_=lloyd(2,np.array([-2.,.5]),200)
a1.vlines(mu,0,.5,colors='r',ls='--');a1.vlines([0],0,.4,colors='b');a1.set_xlabel('$x/\\sigma$');a1.set_ylabel('density');a1.set_ylim(0,.55);a1.set_xlim(-3.5,3.5)
a1.text(mu[1]+.1,.45,'$+\\sqrt{2/\\pi}$',fontsize=8)
for init,c,l in [(np.array([-.5,-.2,.2,.5]),'r',LS[0]),(np.array([-3,-1,1,3.]),'b',LS[1]),(np.array([-2,-1.5,-1,2.]),'k',LS[2])]:
    _,_,Ds=lloyd(4,init,30);a2.plot(np.arange(1,31),Ds,c,ls=l)
a2.axhline(0.1175,color='g',ls=':');a2.set_xlabel('iteration $k$');a2.set_ylabel('$D/\\sigma^2$');a2.set_xlim(1,30);a2.set_ylim(0.1,0.4)
Ls=2**np.arange(1,6);Dq=[lloyd(L,np.linspace(-2,2,L),400)[2][-1] for L in Ls]
Rr=np.linspace(0,5,100);a3.semilogy(Rr,2.0**(-2*Rr),'r-',label=r'$D(R)=2^{-2R}$');a3.semilogy(np.log2(Ls),Dq,'ko',label='Lloyd--Max, $L=2^R$')
a3.set_xlabel('$R$ (bit)');a3.set_ylabel('$D/\\sigma^2$');a3.set_xlim(0,5);a3.set_ylim(1e-3,1);a3.legend(fontsize=8)
S(fig,'ch09_quant',params=dict(Dq=[float(d) for d in Dq]))
