from figstyle import *
S=lambda fig,*a,**k:(fig.tight_layout(),save(fig,*a,**k))
from matplotlib.patches import Rectangle
# --- typical set for f=c exp(-x^4), n=2 ; and concentration of (1/n) sum x^4
rng=np.random.default_rng(3);from scipy import special
c=1/(2*special.gamma(1.25))
def samp(n):  # |x|^4 ~ Gamma(1/4)
    g=rng.gamma(0.25,1,n);return rng.choice([-1,1],n)*g**0.25
fig,(a1,a2)=plt.subplots(1,2,figsize=(6.8,3.0),gridspec_kw=dict(width_ratios=[1,1.15]))
th=np.linspace(0,2*np.pi,2000);d=0.06
for lev,fc in [(0.25+d,'0.8'),(0.25-d,'w')]:
    r=(2*lev/(np.cos(th)**4+np.sin(th)**4))**0.25;a1.fill(r*np.cos(th),r*np.sin(th),fc,ec='k',lw=.6)
xy=np.array([samp(300),samp(300)]);a1.plot(*xy,'r.',ms=2)
r0=(2*.25)**.5;a1.plot(r0*np.cos(th),r0*np.sin(th),'b--',lw=1,label=r'$\ell_2$ circle')
a1.set_aspect('equal');a1.set_xlim(-1.6,1.6);a1.set_ylim(-1.6,1.6);a1.set_xlabel('$x_1$');a1.set_ylabel('$x_2$');a1.legend(loc='upper right',fontsize=8)
for n,l,col in [(2,LS[0],'k'),(10,LS[1],'b'),(100,LS[2],'r'),(1000,LS[3],'g')]:
    s=np.mean(samp(n*4000).reshape(4000,n)**4,axis=1);a2.hist(s,bins=80,range=(0,1),density=True,histtype='step',color=col,ls=l,label='$n=%d$'%n)
a2.axvline(.25,color='0.5',lw=.8);a2.set_xlabel(r'$\frac{1}{n}\sum_i x_i^4$');a2.set_ylabel('density');a2.set_xlim(0,1);a2.set_ylim(0,25);a2.legend(fontsize=8)
S(fig,'ch09_typshell',params=dict(delta=d,seed=3))
# --- max entropy at fixed variance
x=np.linspace(-3.5,3.5,1000);s2=1
g=np.exp(-x**2/2)/np.sqrt(2*np.pi);b=1/np.sqrt(2);l=np.exp(-abs(x)/b)/(2*b);w=np.sqrt(3);u=(abs(x)<=w)/(2*w)
fig,ax=plt.subplots(figsize=(5.2,3.2))
for f,col,ls_,n,h in [(g,'r',LS[0],'Gaussian',.5*np.log(2*np.pi*np.e)),(l,'b',LS[1],'Laplace',1+np.log(2*b)),(u,'k',LS[2],'uniform',np.log(2*w))]:
    ax.plot(x,f,col,ls=ls_,label=r'%s, $h=%.3f$ nat'%(n,h))
ax.set_xlabel(r'$v/\sigma$');ax.set_ylabel(r'$p(v)\,\sigma$');ax.set_xlim(-3.5,3.5);ax.set_ylim(0,.75);ax.legend()
S(fig,'ch09_maxent')
# --- water filling panels
fig,(a1,a2,a3)=plt.subplots(1,3,figsize=(7.0,2.7))
def wf(ax,N,lev,cols=('b','c')):
    for i,(n,L) in enumerate(zip(N,lev)):
        ax.add_patch(Rectangle((i+.1,0),.8,n,fc='0.7',ec='k'));
        if L>n: ax.add_patch(Rectangle((i+.1,n),.8,L-n,fc=cols[i],alpha=.35,ec=cols[i]))
    ax.set_xlim(0,len(N));ax.set_xticks([.5+i for i in range(len(N))])
s1,s2=3.0,1.0
for ax,Pt in [(a1,0.6),(a2,3.0)]:
    nu=s2+Pt if s2+Pt<=s1 else (s1+s2+Pt)/2
    wf(ax,[s1,s2],[max(nu,s1) if nu>s1 else s1,nu]);ax.hlines(nu,.05,1.95,color='r',ls='--',lw=1)
    ax.set_xticklabels(['$\\sigma_1^2=3$','$\\sigma_2^2=1$']);ax.set_ylim(0,4.2);ax.set_ylabel('level');ax.set_xlabel(r'$2P=%.1f$'%Pt)
N=[3,2];bt=[1,2];nu=8.5;lev=[nu/bt[0],nu/bt[1]]
wf(a3,N,lev);a3.set_xticklabels(['$N_1=3$','$N_2=2$']);a3.set_ylim(0,10);a3.set_xlabel(r'levels $\nu/\beta_i$, $\nu=8.5$')
for i,L in enumerate(lev): a3.hlines(L,i+.05,i+.95,color='r',ls='--',lw=1);a3.text(i+.5,L+.15,'$P_%d=%.2f$'%(i+1,L-N[i]),ha='center',fontsize=8)
S(fig,'ch09_waterfill',params=dict(s1=s1,s2=s2,nu=nu))
# --- train
fig,ax=plt.subplots(figsize=(5.2,3.2));n=np.logspace(0,5,60).astype(int);P=1.0;N=1.0
cum=np.array([np.sum(.5*np.log2(1+P/(np.arange(1,k+1)**2*N))) for k in n])
ax.loglog(n,cum/n,'r-',label=r'uniform power $P_i=P$')
ax.loglog(n,.5*np.log2(1+n*P/N)/n,'b--',label='all energy $nP$ in first symbol')
K=np.sqrt(n);bound=(K/2*np.log2(1+n*P/(K*N))+n*P*np.log2(np.e)/(2*K**2*N))/n
ax.loglog(n,bound,'k-.',label=r'bound with split $K=\sqrt{n}$')
ax.set_xlabel('block length $n$');ax.set_ylabel('bit per channel use');ax.set_xlim(1,1e5);ax.set_ylim(1e-5,3);ax.legend(fontsize=8)
S(fig,'ch09_train',params=dict(P=P,N=N))
