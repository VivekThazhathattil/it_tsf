"""Source-coding figures for ch21: Huffman block redundancy, LZ78 universality, quantisation, transform coding, turbulence compression."""
import numpy as np, sys, os, heapq, itertools
sys.path.insert(0, os.path.dirname(__file__)); import figstyle as fs
import matplotlib.pyplot as plt
from scipy.stats import norm
from scipy.fft import dct
rng=np.random.default_rng(3)
h2=lambda x:-x*np.log2(x)-(1-x)*np.log2(1-x)
# 1 Huffman block coding of Bernoulli(0.1)
def huffL(p):
    h=[(x,i) for i,x in enumerate(p)];heapq.heapify(h);c=len(p);L=0
    while len(h)>1:
        a=heapq.heappop(h);b=heapq.heappop(h);L+=a[0]+b[0];heapq.heappush(h,(a[0]+b[0],c));c+=1
    return L
q=0.1; ns=range(1,13); Ls=[]
for n in ns:
    ks=np.arange(n+1); from scipy.special import comb
    p=np.concatenate([np.full(int(comb(n,k)),q**k*(1-q)**(n-k)) for k in ks]); Ls.append(huffL(list(p))/n)
fig,ax=plt.subplots(); ax.plot(list(ns),Ls,'ro-',ms=4,label='Huffman on blocks of $n$ symbols'); ax.axhline(h2(q),color='k',label='entropy $h(0.1)=0.469$')
ax.plot(list(ns),[h2(q)+1/n for n in ns],'b--',label='upper bound $H+1/n$')
ax.set_xlabel('block length $n$'); ax.set_ylabel('bits per source symbol'); ax.legend(); ax.set_yscale('log')
fs.save(fig,'ch21_huffblock',params=dict(q=q)); print('huff blocks',[round(x,4) for x in Ls])
# 2 LZ78 on Bernoulli(0.1) and 1st-order Markov
def lz78_len(s):
    d={():0}; w=(); c=0
    for x in s:
        if w+(x,) in d: w=w+(x,)
        else: d[w+(x,)]=len(d); c+=1; w=()
    return c+(1 if w else 0)
def cost(s):
    c=lz78_len(s); return c*(np.log2(c)+1)/len(s)   # c(log2 c + 1) bits: pointer + one new bit
N=200000; fig,ax=plt.subplots()
for qq,col,ls in [(0.1,'r','-'),(0.3,'b','--')]:
    s=(rng.random(N)<qq).astype(int); ns_=np.unique(np.logspace(2.3,5.3,16).astype(int))
    ax.semilogx(ns_,[cost(tuple(s[:n])) for n in ns_],col+'o',ls=ls,ms=3,label=f'LZ78, Bernoulli({qq})'); ax.axhline(h2(qq),color=col,ls=':',lw=1)
ax.set_xlabel('sequence length $n$'); ax.set_ylabel('LZ78 code length (bits per symbol)'); ax.legend(fontsize=8); ax.set_ylim(0,1.6)
fs.save(fig,'ch21_lz',params=dict(N=N)); 
for n in [1000,10000,100000]:
    s=(rng.random(n)<0.1).astype(int); print('lz',n,cost(tuple(s)))
# 3 quantisation: Gaussian
x=np.linspace(-8,8,160001); px=norm.pdf(x); dx=x[1]-x[0]
def lloyd(N,it=500):
    t=np.linspace(-2.5,2.5,N+1)[1:-1] if N>1 else np.array([]); 
    lev=np.linspace(-2,2,N)
    for _ in range(it):
        t=(lev[1:]+lev[:-1])/2; edges=np.concatenate([[-np.inf],t,[np.inf]])
        for i in range(N):
            a,b=edges[i],edges[i+1]; m=norm.cdf(b)-norm.cdf(a); lev[i]=(norm.pdf(a)-norm.pdf(b))/m
    edges=np.concatenate([[-np.inf],(lev[1:]+lev[:-1])/2,[np.inf]]); D=1-sum((norm.cdf(edges[i+1])-norm.cdf(edges[i]))*lev[i]**2 for i in range(N)); return D
LM={r:lloyd(2**r) for r in range(1,6)}; print('Lloyd-Max D',LM)
def ecsq(delta):
    k=np.arange(-int(12/delta),int(12/delta)+1); a=(k-0.5)*delta; b=(k+0.5)*delta
    P=norm.cdf(b)-norm.cdf(a); P=P[P>1e-300]; H=-(P*np.log2(P)).sum()
    # centroid reconstruction
    kk=np.arange(-int(12/delta),int(12/delta)+1); a=(kk-0.5)*delta; b=(kk+0.5)*delta; m=norm.cdf(b)-norm.cdf(a); ok=m>1e-300
    lev=np.where(ok,(norm.pdf(a)-norm.pdf(b))/np.where(ok,m,1),0); D=1-(m*lev**2).sum(); return H,D
deltas=np.logspace(-1.3,0.6,40); HD=np.array([ecsq(d) for d in deltas])
fig,ax=plt.subplots(); R=np.linspace(0.05,6,100)
ax.plot(R,6.0206*R,'k-',label='Shannon bound $R(D)$: $6.02R$ dB')
ax.plot(HD[:,0],-10*np.log10(HD[:,1]),'r--',label='uniform quantiser + entropy coding')
ax.plot(list(LM),[-10*np.log10(v) for v in LM.values()],'bs-.',ms=4,label='Lloyd--Max, fixed length $R=\\log_2 N$')
ax.set_xlim(0,6); ax.set_ylim(0,36); ax.set_xlabel('rate $R$ (bits per sample)'); ax.set_ylabel('SNR $=10\\log_{10}(\\sigma^2/D)$ (dB)'); ax.legend()
fs.save(fig,'ch21_quant',params={})
for r in [1,2,3,4,5]: print('LM SNR',r,-10*np.log10(LM[r]), 'gap to 6.02R',6.0206*r+10*np.log10(LM[r]))
i=np.argmin(abs(HD[:,0]-3)); print('ECSQ R',HD[i,0],'SNR',-10*np.log10(HD[i,1]),'gap',6.0206*HD[i,0]+10*np.log10(HD[i,1]))
i=np.argmin(abs(HD[:,0]-5)); print('ECSQ R',HD[i,0],'gap',6.0206*HD[i,0]+10*np.log10(HD[i,1]), 'bits gap',(6.0206*HD[i,0]+10*np.log10(HD[i,1]))/6.0206)
print('pi e/6 dB',10*np.log10(np.pi*np.e/6))
print('G: cube',1/12,'hex',5/(36*np.sqrt(3)),'sphere',1/(2*np.pi*np.e), 'dB hex',10*np.log10((1/12)/(5/(36*np.sqrt(3)))),'E8',10*np.log10((1/12)/0.071682),'Leech',10*np.log10((1/12)/0.065771))
# 4 transform coding AR(1)
rho=0.95; Nb=8
Cm=rho**np.abs(np.subtract.outer(np.arange(Nb),np.arange(Nb)))
T=dct(np.eye(Nb),norm='ortho',axis=0); var=np.diag(T@Cm@T.T)
gain=np.mean(var)/np.exp(np.mean(np.log(var))); print('DCT var',np.round(var,4),'coding gain dB',10*np.log10(gain))
fig,ax=plt.subplots(); ax.semilogy(np.arange(Nb),var,'ko-',label='DCT coefficient variance (AR(1), $\\rho=0.95$)'); ax.axhline(1,color='r',ls='--',label='variance of raw samples (1.0)')
ax.axhline(np.exp(np.mean(np.log(var))),color='b',ls='-.',label='geometric mean of variances'); ax.set_xlabel('DCT frequency index $k$'); ax.set_ylabel('variance'); ax.legend(fontsize=8)
fs.save(fig,'ch21_transform',params=dict(rho=rho,N=Nb))
for Nb2 in [2,4,8,16,64]:
    Cm2=rho**np.abs(np.subtract.outer(np.arange(Nb2),np.arange(Nb2))); T2=dct(np.eye(Nb2),norm='ortho',axis=0); v=np.diag(T2@Cm2@T2.T); print(Nb2,10*np.log10(np.mean(v)/np.exp(np.mean(np.log(v)))))
print('limit',10*np.log10(1/(1-rho**2)))
# 5 turbulence-like signal compression
M=2**14; k=np.fft.rfftfreq(M,1/M)[1:]
def field(slope,kc):
    amp=np.zeros(M//2+1); amp[1:]=np.sqrt(k**(-slope))*np.exp(-(k/kc)**2)  # |u_k|^2 ~ E(k)
    ph=np.exp(2j*np.pi*rng.random(M//2+1)); u=np.fft.irfft(amp*ph*M); return u/u.std()
fig,ax=plt.subplots()
for name,u,c,ls in [('$E(k)\\sim k^{-5/3}$, cutoff $k_c=2000$',field(5/3,2000),'r','-'),('$E(k)\\sim k^{-5/3}$, cutoff $k_c=300$',field(5/3,300),'b','--'),('white noise',rng.standard_normal(M),'k',':')]:
    cf=dct(u,norm='ortho'); s=np.sort(cf**2)[::-1]; err=1-np.cumsum(s)/s.sum(); fr=np.arange(1,M+1)/M
    ax.loglog(fr,err,c,ls=ls,label=name)
    j=np.argmax(err<1e-3); print(name,'frac for rel L2^2 error<1e-3:',fr[j],'1e-2:',fr[np.argmax(err<1e-2)])
ax.set_xlabel('fraction of DCT coefficients kept (largest first)'); ax.set_ylabel('relative squared error $\\|u-\\tilde u\\|^2/\\|u\\|^2$'); ax.legend(fontsize=8); ax.set_xlim(1e-3,1); ax.set_ylim(1e-6,1.5)
fs.save(fig,'ch21_turbcomp',params=dict(M=M))
