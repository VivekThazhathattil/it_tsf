"""ch23 round 6: OU forecast relative entropy, effective sample size/Cramer-Rao, Wiener vs Kalman, surrogate failure, corr vs MI, chaos vs coin."""
import numpy as np, figstyle as fs
from scipy.signal import lfilter
from scipy.linalg import solve_discrete_are
from scipy.optimize import brentq
plt = fs.plt; rng = np.random.default_rng(6)
def pm(s): print(s, flush=True)
# ---- A: relative entropy of OU forecast
pm('--- A OU forecast relative entropy')
lt = np.linspace(0.02, 4, 200); e2 = np.exp(-2*lt)
Dtot = -0.5*np.log2(1-e2); Dsig = 0.5*e2/np.log(2)   # mean-shift part, averaged over x0 ~ N(0,1): <m^2>=e2
Ddis = Dtot - Dsig
tc = brentq(lambda x: -0.5*np.log2(1-np.exp(-2*x))-0.1, 0.1, 5); pm('lambda t for 0.1 bit: %.4f'%tc)
for x in [0.1,0.5,1,2]: pm('lt=%.1f total %.4f signal %.4f dispersion %.4f bit'%(x,-0.5*np.log2(1-np.exp(-2*x)),0.5*np.exp(-2*x)/np.log(2),-0.5*np.log2(1-np.exp(-2*x))-0.5*np.exp(-2*x)/np.log(2)))
# Monte-Carlo check: exact OU transition, histogram MI of (x0, xt)
M = 2_000_000; chk = []
for x in [0.1,0.3,0.7,1.2,2.0]:
    x0 = rng.standard_normal(M); xt = x0*np.exp(-x)+np.sqrt(1-np.exp(-2*x))*rng.standard_normal(M)
    H,_,_ = np.histogram2d(x0, xt, bins=60, range=[[-4,4],[-4,4]]); P = H/H.sum(); px = P.sum(1,keepdims=True); py = P.sum(0,keepdims=True)
    m = P>0; mi = (P[m]*np.log2(P[m]/(px@py)[m])).sum(); chk.append((x,mi,-0.5*np.log2(1-np.exp(-2*x)))); pm('lt=%.1f MC (histogram) %.4f vs formula %.4f bit'%chk[-1])
fig,ax = plt.subplots(figsize=(5.2,3.3))
ax.plot(lt,Dtot,'k-',label='total $-\\frac{1}{2}\\log_2(1-\\mathrm{e}^{-2\\lambda t})$'); ax.plot(lt,Dsig,'r--',label='shift of the mean'); ax.plot(lt,Ddis,'b-.',label='narrowing of the spread')
ax.plot([c[0] for c in chk],[c[1] for c in chk],'go',ms=4,label='Monte-Carlo histogram'); ax.set_ylim(0,2.2)
ax.set_xlabel('forecast lead $\\lambda t$ (relaxation times)'); ax.set_ylabel('information in forecast (bit)'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig,'ch23_more6_oukl',params=dict(M=M))
# ---- B: effective sample size
pm('--- B effective N'); T=2e-3; fs_=20e3; dt=1/fs_; rho=np.exp(-dt/T); sig=0.8
for rec in [10.0]:
    N=int(rec*fs_); Ne=N*(1-rho)/(1+rho); pm('N=%d rho=%.5f Neff=%.1f duration/(2T)=%.1f; std mean true %.4f naive %.4f m/s'%(N,rho,Ne,rec/(2*T),sig/np.sqrt(Ne),sig/np.sqrt(N)))
Ns=np.array([50,100,200,500,1000,2000,5000,10000,20000]); trials=6000; Nmax=Ns.max(); means={n:[] for n in Ns}
for b in range(6):
    e=rng.standard_normal((trials//6,Nmax))*np.sqrt(1-rho**2); e[:,0]=rng.standard_normal(trials//6)
    x=lfilter([1],[1,-rho],e,axis=1)*sig
    for n in Ns: means[n].append(x[:,:n].mean(1))
emp=np.array([np.concatenate(means[n]).std() for n in Ns]); 
def varmean(N,r): return sig**2/N*((1+r)/(1-r)-2*r*(1-r**N)/(N*(1-r)**2))
ex=np.sqrt(varmean(Ns,rho)); naive=sig/np.sqrt(Ns); cr=sig*np.sqrt((1+rho)/(2+(Ns-2)*(1-rho)))
for n,a,b_,c,d in zip(Ns,emp,ex,naive,cr): pm('N=%6d empirical %.4f exact %.4f CRB %.4f naive %.4f'%(n,a,b_,d,c))
# coverage of naive 95% CI at N=20000
x=lfilter([1],[1,-rho],rng.standard_normal((600,20000))*np.sqrt(1-rho**2),axis=1)*sig; mm=x.mean(1); ss=x.std(1,ddof=1)
cov_naive=np.mean(np.abs(mm)<1.96*ss/np.sqrt(20000)); Neff=20000*(1-rho)/(1+rho); cov_eff=np.mean(np.abs(mm)<1.96*ss/np.sqrt(Neff)); pm('coverage naive %.3f, with Neff %.3f'%(cov_naive,cov_eff))
fig,ax=plt.subplots(figsize=(5.2,3.3)); ax.loglog(Ns,naive,'r--',label='naive $\\sigma/\\sqrt{N}$'); ax.loglog(Ns,ex,'k-',label='exact (AR(1) sum)'); ax.loglog(Ns,emp,'bo',ms=4,label='simulation, 6000 records'); ax.loglog(Ns,cr,'g:',label='Cramer-Rao bound')
ax.set_xlabel('number of samples $N$ ($T=2$ ms, 20 kHz)'); ax.set_ylabel('standard error of the mean (m/s)'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig,'ch23_more6_neff',params=dict(T=T,fs=fs_,sig=sig))
# ---- C: Wiener vs Kalman
pm('--- C Wiener vs Kalman'); a=0.95; q=1-a**2; r=0.5
P=solve_discrete_are(np.array([[a]]).T,np.array([[1.]]),np.array([[q]]),np.array([[r]]))[0,0]  # prior (predicted) variance
K=P/(P+r); Pf=(1-K)*P; pm('prior var %.4f gain K %.4f filtered var %.4f'%(P,K,Pf))
w=np.linspace(-np.pi,np.pi,200001); Sx=q/np.abs(1-a*np.exp(-1j*w))**2; H=Sx/(Sx+r); mse_nc=np.trapezoid(Sx*r/(Sx+r),w)/(2*np.pi); pm('noncausal Wiener MSE %.4f; measurement MSE %.4f; Var x=%.4f; check int Sx = %.4f'%(mse_nc,r,1.0,np.trapezoid(Sx,w)/(2*np.pi)))
Nn=200000; x=lfilter([1],[1,-a],rng.standard_normal(Nn)*np.sqrt(q)); x=x/np.std(x); y=x+np.sqrt(r)*rng.standard_normal(Nn)
xk=np.zeros(Nn); m=0.
for n in range(Nn):
    mp=a*m if n else 0.; m=mp+K*(y[n]-mp); xk[n]=m
Y=np.fft.rfft(y); wf=np.fft.rfftfreq(Nn)*2*np.pi; Hw=(q/np.abs(1-a*np.exp(-1j*wf))**2); Hw=Hw/(Hw+r); xw=np.fft.irfft(Y*Hw,Nn)
pm('simulated MSE: raw %.4f Kalman(filter) %.4f Wiener(noncausal) %.4f'%(np.mean((y-x)**2),np.mean((xk-x)**2),np.mean((xw-x)**2)))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1)); s=slice(1000,1200); tt=np.arange(200)
ax[0].plot(tt,y[s],'c-',lw=0.7,label='measurement'); ax[0].plot(tt,x[s],'k-',label='truth'); ax[0].plot(tt,xk[s],'r--',label='Kalman (causal)'); ax[0].plot(tt,xw[s],'b-.',label='Wiener (non-causal)'); ax[0].set_xlabel('sample $n$'); ax[0].set_ylabel('normalised velocity'); ax[0].legend(fontsize=7,ncol=2,loc='upper center'); ax[0].set_ylim(-4.2,5)
wp=w[w>=0]; ax[1].semilogy(wp,Sx[w>=0],'k-',label='signal $S_x(\\omega)$'); ax[1].axhline(r,color='r',ls='--',label='noise $r$'); ax[1].semilogy(wp,H[w>=0]*1,'b-.',label='Wiener gain $H(\\omega)$'); ax[1].set_xlabel('frequency $\\omega$ (rad/sample)'); ax[1].set_ylabel('spectrum or gain'); ax[1].legend(fontsize=7,loc='upper right'); fig.tight_layout(); fs.save(fig,'ch23_more6_wiener',params=dict(a=a,r=r))
# ---- D: surrogates
pm('--- D surrogates'); N=2000; rhos=0.98; ntr=400; ns=199; fp_shuf=0; fp_phase=0; fp_t=0; rr=[]
def ar1(n): return lfilter([1],[1,-rhos],rng.standard_normal(n)*np.sqrt(1-rhos**2))
def prand(x):
    X=np.fft.rfft(x); ph=np.exp(2j*np.pi*rng.random(len(X))); ph[0]=1; return np.fft.irfft(np.abs(X)*ph,len(x))
for t in range(ntr):
    x=ar1(N); y=ar1(N); rs_=np.corrcoef(x,y)[0,1]; r0=abs(rs_); rr.append(rs_)
    sh=np.array([abs(np.corrcoef(rng.permutation(x),y)[0,1]) for _ in range(ns)]); ph=np.array([abs(np.corrcoef(prand(x),y)[0,1]) for _ in range(ns)])
    fp_shuf+=r0>np.quantile(sh,0.95); fp_phase+=r0>np.quantile(ph,0.95)
pm('false positives (nominal 5%%): shuffle %.3f, phase-randomised %.3f; std of r: %.4f, predicted %.4f, shuffle-null std 1/sqrt(N)=%.4f'%(fp_shuf/ntr,fp_phase/ntr,np.std(rr),np.sqrt((1+rhos**2)/(1-rhos**2)/N),1/np.sqrt(N)))
x=ar1(N); y=ar1(N); sh=[np.corrcoef(rng.permutation(x),y)[0,1] for _ in range(1000)]; ph=[np.corrcoef(prand(x),y)[0,1] for _ in range(1000)]
fig,ax=plt.subplots(figsize=(5.2,3.3)); bins=np.linspace(-0.8,0.8,60)
ax.hist(sh,bins,color='r',alpha=0.5,density=True,label='shuffled surrogates'); ax.hist(ph,bins,histtype='step',color='b',density=True,lw=1.4,label='phase-randomised'); ax.hist(rr,bins,histtype='step',color='k',ls='--',density=True,lw=1.4,label='truth: 400 independent pairs')
ax.set_xlabel('sample correlation $r$ of two independent records'); ax.set_ylabel('probability density'); ax.legend(fontsize=7,loc='upper right'); fig.tight_layout(); fs.save(fig,'ch23_more6_surr',params=dict(N=N,rho=rhos))
# ---- E: correlation vs MI
pm('--- E corr vs MI'); xg=np.linspace(-6,6,1201); dx=xg[1]-xg[0]; yg=np.linspace(-3,12,1501); dy=yg[1]-yg[0]
def mi_num(sn):
    px=np.exp(-xg**2/2)/np.sqrt(2*np.pi); Pxy=px[:,None]*np.exp(-(yg[None,:]-xg[:,None]**2)**2/(2*sn**2))/np.sqrt(2*np.pi*sn**2); py=(Pxy*dx).sum(0)
    m=Pxy>1e-300; I=np.sum(Pxy[m]*np.log2(Pxy[m]/(px[:,None]*py[None,:])[m]))*dx*dy; return I
sns=np.array([0.05,0.1,0.2,0.3,0.5,1,2,4]); mis=np.array([mi_num(s) for s in sns])
for s,m_ in zip(sns,mis): pm('noise %.2f MI %.4f bit'%(s,m_))
xs=rng.standard_normal(200000); ys=xs**2+0.3*rng.standard_normal(200000); pm('sample corr(x,y)=%.4f ; corr(|x|,y)=%.4f ; Gaussian-formula MI=%.5f bit'%(np.corrcoef(xs,ys)[0,1],np.corrcoef(np.abs(xs),ys)[0,1],-0.5*np.log2(1-np.corrcoef(xs,ys)[0,1]**2)))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1)); ax[0].plot(xs[:3000],ys[:3000],'k.',ms=1.5); ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$y=x^2+0.3\\,n$')
ax[1].semilogx(sns,mis,'ko-',ms=4); ax[1].axhline(0,color='r',ls='--',label='Gaussian formula from $r=0$'); ax[1].set_xlabel('noise level $\\sigma_n$'); ax[1].set_ylabel('mutual information (bit)'); ax[1].legend(fontsize=8); fig.tight_layout(); fs.save(fig,'ch23_more6_corrmi')
# ---- F: chaos vs coin
pm('--- F chaos vs coin'); Nn=1_000_000; x=np.empty(Nn); x[0]=0.123456789
for i in range(1,Nn): x[i]=4*x[i-1]*(1-x[i-1])
bits=(x>0.5).astype(int); coin=rng.integers(0,2,Nn)
def Hn(b,n):
    w=np.zeros(len(b)-n+1,dtype=int)
    for k in range(n): w=w*2+b[k:len(b)-n+1+k]
    p=np.bincount(w,minlength=2**n)/len(w); p=p[p>0]; return -(p*np.log2(p)).sum()
ns_=np.arange(1,13); hc=np.array([Hn(bits,n)/n for n in ns_]); hk=np.array([Hn(coin,n)/n for n in ns_])
pm('H_n/n chaos '+' '.join('%.4f'%v for v in hc)); pm('H_n/n coin  '+' '.join('%.4f'%v for v in hk))
pm('lag-1 corr of bits: chaos %.4f coin %.4f'%(np.corrcoef(bits[:-1],bits[1:])[0,1],np.corrcoef(coin[:-1],coin[1:])[0,1]))
pm('fraction of ones: chaos %.4f coin %.4f'%(bits.mean(),coin.mean()))
# prediction of next bit from the current state (x) vs from past bits
pred=(4*x[:-1]*(1-x[:-1])>0.5).astype(int); pm('predict next bit knowing x_n exactly: accuracy %.4f; coin guess 0.5 by definition'%np.mean(pred==bits[1:]))
a_=np.empty(80); b_=np.empty(80); a_[0]=0.3; b_[0]=0.3+1e-12
for i in range(1,80): a_[i]=4*a_[i-1]*(1-a_[i-1]); b_[i]=4*b_[i-1]*(1-b_[i-1])
d=np.abs(a_-b_); first=np.argmax(d>0.1); pm('1e-12 error reaches 0.1 at step %d (log2(1e11)=%.1f)'%(first,np.log2(1e11)))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1)); ax[0].plot(ns_,hc,'ko-',ms=4,label='logistic $r=4$, symbol $x>1/2$'); ax[0].plot(ns_,hk,'r--s',ms=4,label='fair coin'); ax[0].set_ylim(0.9,1.02); ax[0].set_xlabel('word length $n$'); ax[0].set_ylabel('$H_n/n$ (bit per symbol)'); ax[0].legend(fontsize=8,loc='lower left')
ax[1].semilogy(np.arange(80),d+1e-17,'k-',label='$|\\Delta x_n|$, initial gap $10^{-12}$'); ax[1].semilogy(np.arange(80),1e-12*2.0**np.arange(80),'r--',label='$10^{-12}\\,2^n$'); ax[1].set_ylim(1e-13,3); ax[1].set_xlabel('step $n$'); ax[1].set_ylabel('separation'); ax[1].legend(fontsize=8,loc='lower right'); fig.tight_layout(); fs.save(fig,'ch23_more6_coin')
