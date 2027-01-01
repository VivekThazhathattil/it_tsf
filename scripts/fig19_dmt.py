import numpy as np, figstyle as fs
rng=np.random.default_rng(2)
def dmt(nt,nr,r):
    k=min(nt,nr); pts=[(j,(nt-j)*(nr-j)) for j in range(k+1)]
    return np.interp(r,[p[0] for p in pts],[p[1] for p in pts])
fig,ax=fs.plt.subplots(figsize=(5.2,3.4))
for (nt,nr),c,ls in [((1,1),'k','-'),((1,2),'c',':'),((2,1),'m','-.'),((2,2),'r','--'),((3,3),'b','-')]:
    r=np.linspace(0,min(nt,nr),200); ax.plot(r,dmt(nt,nr,r),color=c,ls=ls,label=r'$%d\times%d$'%(nr,nt))
ax.set_xlabel(r'multiplexing gain $r$'); ax.set_ylabel(r'diversity gain $d(r)$'); ax.legend(title=r'$n_r\times n_t$'); ax.set_xlim(0,3.05)
fs.save(fig,'ch19_dmt',params=dict(formula='piecewise linear through (k,(nt-k)(nr-k))'))
# Alamouti BER, BPSK, Rayleigh
N=2_000_000; dB=np.arange(0,31,3); out={k:[] for k in ['1x1','mrc','ala']}
Q=lambda x: 0.5*__import__('scipy.special',fromlist=['erfc']).erfc(x/np.sqrt(2))
cn=lambda *s:(rng.standard_normal(s)+1j*rng.standard_normal(s))/np.sqrt(2)
for d in dB:
    snr=10**(d/10); sig=np.sqrt(1/(2*snr))
    b=rng.integers(0,2,N)*2-1.
    h=cn(N); y=h*b+sig*cn(N)*np.sqrt(2)  # noise variance 1/snr complex
    out['1x1'].append(np.mean(np.sign((np.conj(h)*y).real)!=b))
    h1,h2=cn(N),cn(N); n=lambda: np.sqrt(1/snr)*cn(N)
    y1=h1*b+h2*b+n()  # placeholder replaced below
    # MRC 1x2: total power snr per receive antenna
    ya=h1*b+n(); yb=h2*b+n(); z=np.conj(h1)*ya+np.conj(h2)*yb
    out['mrc'].append(np.mean(np.sign(z.real)!=b))
    # Alamouti 2x1: total transmit power 1 -> each antenna 1/2
    s1=b; s2=rng.integers(0,2,N)*2-1.
    r1=np.sqrt(.5)*(h1*s1+h2*s2)+n(); r2=np.sqrt(.5)*(-h1*np.conj(s2)+h2*np.conj(s1))+n()
    z1=np.conj(h1)*r1+h2*np.conj(r2)
    out['ala'].append(np.mean(np.sign(z1.real)!=s1))
fig,ax=fs.plt.subplots(figsize=(5.2,3.4))
ax.semilogy(dB,np.maximum(out['1x1'],1e-7),'k-o',ms=3,label=r'$1\times1$ (no diversity)')
ax.semilogy(dB,np.maximum(out['ala'],1e-7),'r--s',ms=3,label=r'Alamouti $2\times1$')
ax.semilogy(dB,np.maximum(out['mrc'],1e-7),'b-.^',ms=3,label=r'receive diversity $1\times2$ (MRC)')
ax.semilogy(dB,0.5*(10**(-dB/10*0)) *0+Q(np.sqrt(2*10**(dB/10))),'c:',label='AWGN')
ax.set_ylim(1e-6,1); ax.set_xlabel('average SNR $E_b/N_0$ (dB)'); ax.set_ylabel('bit error rate'); ax.legend()
fs.save(fig,'ch19_alamouti',params=dict(N=N,mod='BPSK',note='Alamouti total transmit power equal to single-antenna power'))
for k in out: print(k,np.round(out[k],5))
