"""Extra figures for chapter 19: MIMO receivers, secrecy outage, pilot overhead, diversity order, Marchenko-Pastur capacity."""
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.special import exp1, comb
from scipy.integrate import quad
rng=np.random.default_rng(11)
cn=lambda *s:(rng.standard_normal(s)+1j*rng.standard_normal(s))/np.sqrt(2)
# A: receivers
def rates(nt,snrdb,T=3000):
    out=np.zeros(3)
    for snr in [10**(snrdb/10)]:
        for _ in range(T):
            H=cn(nt,nt); G=H.conj().T@H
            cap=np.linalg.slogdet(np.eye(nt)+snr/nt*G)[1]/np.log(2)
            zf=np.sum(np.log2(1+snr/nt/np.real(np.diag(np.linalg.inv(G)))))
            Mi=np.linalg.inv(np.eye(nt)+snr/nt*G); mm=np.sum(np.log2(1/np.real(np.diag(Mi))))
            out+=[cap,mm,zf]
    return out/T
sd=np.arange(0,31,5); res={nt:np.array([rates(nt,s,800) for s in sd]) for nt in (2,4)}
fig,ax=plt.subplots(1,2,figsize=(6.8,3.2))
for a,nt in zip(ax,(2,4)):
    r=res[nt]; a.plot(sd,r[:,0],'k-',label='capacity = MMSE-SIC'); a.plot(sd,r[:,1],'r--',label='linear MMSE'); a.plot(sd,r[:,2],'b-.',label='zero forcing')
    a.set_xlabel('SNR (dB)'); a.set_ylabel('sum rate (bit/use)'); a.legend(fontsize=7,loc='upper left')
    a.text(0.55,0.08,'$%d\\times%d$'%(nt,nt),transform=a.transAxes,fontsize=9)
fig.tight_layout(); fs.save(fig,'ch19_more_receivers',params=dict(trials=800))
for nt in (2,4): print('A',nt,np.c_[sd,res[nt]][[2,4,6]])
# B: fading secrecy
gE=10.; Ns=1_000_000; gb=10**(np.arange(-5,31,2.5)/10); xs=np.arange(-5,31,2.5)
x=rng.exponential(size=Ns); y=rng.exponential(size=Ns)
p0=[];p1=[];erg=[]
for g in gb:
    cs=np.maximum(np.log2(1+g*x)-np.log2(1+gE*y),0); p0.append(np.mean(cs==0)); p1.append(np.mean(cs<1)); erg.append(cs.mean())
p0=np.array(p0);p1=np.array(p1);erg=np.array(erg)
fig,ax=plt.subplots(1,2,figsize=(6.8,3.2))
ax[0].semilogy(xs,p0,'ko',ms=3,label='$P(C_s=0)$, simulation'); ax[0].semilogy(xs,gE/(gb+gE),'k-',label='$\\gamma_E/(\\gamma_B+\\gamma_E)$'); ax[0].semilogy(xs,p1,'r--',label='$P(C_s<1)$ (secrecy outage)')
ax[0].set_xlabel('Bob mean SNR $\\gamma_B$ (dB)'); ax[0].set_ylabel('probability'); ax[0].legend(fontsize=7,loc='lower left'); ax[0].set_ylim(1e-2,1.3)
ax[1].plot(xs,erg,'b-.',label='ergodic secrecy rate'); ax[1].plot(xs,np.log2(1+gb)-np.log2(1+gE) if False else np.maximum(np.log2(1+gb)-np.log2(1+gE),0),'g:',label='static (no fading) $[C_B-C_E]^+$')
ax[1].set_xlabel('Bob mean SNR $\\gamma_B$ (dB)'); ax[1].set_ylabel('rate (bit/use)'); ax[1].legend(fontsize=7,loc='upper left')
fig.tight_layout(); fs.save(fig,'ch19_more_secrecy',params=dict(gammaE_dB=10,N=Ns))
for i in (2,6,10,14): print('B',xs[i],p0[i],gE/(gb[i]+gE),p1[i],erg[i])
# C: pilot overhead
def rate(T,tau,rho):
    e=1/(1+tau*rho); a=rho*(1-e)/(1+rho*e); return (1-tau/T)*np.exp(1/a)*exp1(1/a)/np.log(2)
rho=10.; fig,ax=plt.subplots(figsize=(5.0,3.4)); perf=np.exp(1/rho)*exp1(1/rho)/np.log(2)
for T,c,ls in [(10,'k',LS[0]),(50,'r',LS[1]),(200,'b',LS[2])]:
    taus=np.arange(1,min(T-1,40)+1); r=[rate(T,t,rho) for t in taus]; ax.plot(taus,r,color=c,ls=ls,label='$T=%d$'%T)
    print('C T',T,'best tau',taus[int(np.argmax(r))],max(r),'perfect',perf, 'tau=1',r[0])
ax.axhline(perf,color='g',ls=LS[3],label='perfect CSI, no pilots'); ax.set_xlabel('number of pilot symbols $\\tau$'); ax.set_ylabel('rate (bit/use)'); ax.legend(fontsize=7,loc='lower right'); ax.set_ylim(0,3.2)
fs.save(fig,'ch19_more_pilots',params=dict(rho=rho))
for rdb in (0,10,20):
    r_=10**(rdb/10); print('C snr',rdb,[(T,max((rate(T,t,r_),t) for t in range(1,T))) for T in (10,50,200)],np.exp(1/r_)*exp1(1/r_)/np.log(2))
# D: diversity order
def pe(g,L):
    mu=np.sqrt(g/(1+g)); return ((1-mu)/2)**L*sum(comb(L-1+k,k)*((1+mu)/2)**k for k in range(L))
from scipy.special import erfc
gdb=np.arange(0,31,2); g=10**(gdb/10); fig,ax=plt.subplots(figsize=(5.0,3.4))
for L,c,ls in [(1,'k',LS[0]),(2,'r',LS[1]),(4,'b',LS[2])]: ax.semilogy(gdb,pe(g,L),color=c,ls=ls,label='$L=%d$'%L)
ax.semilogy(gdb,0.5*erfc(np.sqrt(g)),'g:',label='AWGN (no fading)')
for L in (1,2,4):
    for sdb in (10,):
        gg=10**(sdb/10); N=1_500_000; G=rng.exponential(size=(L,N)).sum(0); mc=np.mean(rng.standard_normal(N)<-np.sqrt(2*gg*G)); 
        ax.semilogy(sdb,mc,'ko',ms=3,mfc='none'); print('D',L,sdb,pe(gg,L),mc)
ax.set_xlabel('average SNR per bit per branch (dB)'); ax.set_ylabel('bit error probability'); ax.set_ylim(1e-8,1); ax.legend(fontsize=7,loc='lower left')
fs.save(fig,'ch19_more_diversity',params=dict(L=[1,2,4]))
for L in (1,2,4): print('D pe 20dB',L,pe(100.,L),pe(10.,L))
print('awgn',0.5*erfc(np.sqrt(10.)),0.5*erfc(np.sqrt(100.)))
# E: Marchenko-Pastur
f=lambda x:np.sqrt((4-x)/x)/(2*np.pi)
print('MP norm',quad(f,0,4)[0],quad(lambda x:x*f(x),0,4)[0],quad(lambda x:np.log(x)*f(x),0,4)[0])
cap=lambda s:quad(lambda x:np.log2(1+s*x)*f(x),0,4)[0]
n=64; ev=np.concatenate([np.linalg.eigvalsh(cn(n,n)@cn(n,n).conj().T*0+ (lambda H:H@H.conj().T/n)(cn(n,n))) for _ in range(200)])
sdb=np.arange(0,31,5)
mc={m:[np.mean([np.log2(np.linalg.det(np.eye(m)+10**(s/10)/m*(lambda H:H@H.conj().T)(cn(m,m))).real) for _ in range(300)])/m for s in sdb] for m in (2,8,32)}
fig,ax=plt.subplots(1,2,figsize=(6.8,3.2))
ax[0].hist(ev,bins=40,range=(0,4),density=True,color='0.8',edgecolor='k',lw=.4,label='$n=64$, 200 draws'); xx=np.linspace(0.01,4,400); ax[0].plot(xx,f(xx),'r-',label='$\\frac{1}{2\\pi}\\sqrt{(4-x)/x}$')
ax[0].set_xlabel('eigenvalue $x$ of $\\mathbf{H}\\mathbf{H}^{\\mathsf{H}}/n$'); ax[0].set_ylabel('density'); ax[0].set_ylim(0,2); ax[0].legend(fontsize=7,loc='upper right')
for (m,c,ls) in [(2,'k',LS[0]),(8,'b',LS[2]),(32,'c',LS[3])]: ax[1].plot(sdb,mc[m],color=c,ls=ls,marker='o',ms=3,label='$n=%d$ (simulation)'%m)
ss=np.linspace(0,30,100); ax[1].plot(ss,[cap(10**(s/10)) for s in ss],'r--',label='$n\\to\\infty$ (quarter-circle law)'); ax[1].plot(ss,ss/(10*np.log10(2))-1/np.log(2),'g:',label='$\\log_2\\mathsf{snr}-\\log_2 e$')
ax[1].set_xlabel('SNR (dB)'); ax[1].set_ylabel('capacity per antenna (bit/use)'); ax[1].legend(fontsize=7,loc='upper left')
fig.tight_layout(); fs.save(fig,'ch19_more_mp',params=dict(n=64))
print('E',[(s,cap(10**(s/10)),[round(mc[m][i],3) for m in (2,8,32)]) for i,s in enumerate(sdb)])
