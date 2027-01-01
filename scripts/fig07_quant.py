from figstyle import *
from scipy.stats import norm
def cent(t):
    a,b=t[:-1],t[1:];P=norm.cdf(b)-norm.cdf(a);return (norm.pdf(a)-norm.pdf(b))/P,P
def lloyd(c,it=200):
    c=np.array(c,float);hist=[]
    for _ in range(it):
        t=np.r_[-np.inf,(c[1:]+c[:-1])/2,np.inf];cn,P=cent(t);hist.append((c.copy(),t.copy(),1-(P*cn**2).sum() if False else None));
        if np.abs(cn-c).max()<1e-12:break
        c=cn
    t=np.r_[-np.inf,(c[1:]+c[:-1])/2,np.inf];cn,P=cent(t);return c,t,1-(P*cn**2).sum(),hist
def dist(c):
    t=np.r_[-np.inf,(c[1:]+c[:-1])/2,np.inf];cn,P=cent(t)  # MSE with reconstruction c
    a,b=t[:-1],t[1:];m1=norm.pdf(a)-norm.pdf(b)
    m2=P+np.where(np.isfinite(a),a,0)*norm.pdf(a)-np.where(np.isfinite(b),b,0)*norm.pdf(b)
    return (m2-2*c*m1+c**2*P).sum()
c0=np.array([-3.,-1.,0.5,2.]);c=c0.copy();Ds=[dist(c)];Cs=[c.copy()]
for i in range(100):
    t=np.r_[-np.inf,(c[1:]+c[:-1])/2,np.inf];c,_=cent(t);Ds.append(dist(c));Cs.append(c.copy())
Cs=np.array(Cs);print('L=4 levels',Cs[-1],'D',Ds[-1],'D list',Ds[:5])
fig,axs=plt.subplots(1,2,figsize=(6.4,3.0))
x=np.linspace(-4,4,500);axs[0].plot(x,norm.pdf(x),'k-')
ct=Cs[-1];tt=(ct[1:]+ct[:-1])/2
for t_ in tt:axs[0].axvline(t_,color='b',ls='--',lw=1)
for c_ in ct:axs[0].plot(c_,norm.pdf(c_),'ro',ms=5)
axs[0].set_xlim(-4,4);axs[0].set_ylim(0,0.45);axs[0].set_xlabel('$x$');axs[0].set_ylabel(r'$f_X(x)$');axs[0].set_xticks([-4,-2,0,2,4]);axs[0].set_yticks([0,0.1,0.2,0.3,0.4])
axs[0].text(1.3,0.36,'dots: levels\ndashes: thresholds',fontsize=7)
for j,(ls,c_) in enumerate(zip(LS,'rbkc')):axs[1].plot(range(len(Ds)),Cs[:,j],color=c_,ls=ls,label=rf'$c_{j+1}$')
axs[1].set_xlim(0,100);axs[1].set_xticks([0,25,50,75,100]);axs[1].set_ylim(-3.0,2.0);axs[1].set_yticks([-3,-2,-1,0,1,2]);axs[1].set_xlabel('iteration');axs[1].set_ylabel('level $c_i$');axs[1].legend(ncol=2,loc='lower right')
fig.tight_layout();save(fig,'ch07_lloyd_gauss',params=dict(L=4,init=c0.tolist()))
R=[];D=[]
for L in range(1,17):
    c=np.linspace(-2,2,L) if L>1 else np.array([0.]);
    for _ in range(3000):
        t=np.r_[-np.inf,(c[1:]+c[:-1])/2,np.inf];cn,_=cent(t)
        if np.abs(cn-c).max()<1e-13:break
        c=cn
    R.append(np.log2(L));D.append(dist(c))
print(dict(zip(range(1,17),np.round(D,5))))
R=np.array(R);D=np.array(D)
fig,ax=plt.subplots(figsize=(5.2,3.2));r=np.linspace(0,4,100)
ax.semilogy(r,2**(-2*r),'r-',label=r'$D(R)=2^{-2R}$ (Shannon bound)');ax.semilogy(R,D,'ko',label='Lloyd-Max, $L=2^R$ levels')
ax.set_xlim(0,4);ax.set_ylim(0.004,1.2);ax.set_xlabel('rate $R=\\log_2 L$ [bit/sample]');ax.set_ylabel('MSE distortion $D$');ax.set_xticks([0,1,2,3,4]);ax.legend()
save(fig,'ch07_lloyd_vs_rd',params=dict(Lmax=16))
print('gap dB',10*np.log10(D/2**(-2*R)))
