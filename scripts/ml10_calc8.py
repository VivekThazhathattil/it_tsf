import numpy as np
N=4096; x=np.arange(N)*2*np.pi/N
def trunc_err(u,K):
    uh=np.fft.fft(u); k=np.abs(np.fft.fftfreq(N,1/N)); v=np.fft.ifft(uh*(k<=K)).real; return np.linalg.norm(v-u)/np.linalg.norm(u)
profs={'smooth sin x + 0.3 sin 3x':np.sin(x)+0.3*np.sin(3*x),
 'tanh front, width 0.3':-np.tanh((x-np.pi)/0.3)*np.sin(x/2)**0*1.0,
 'tanh front, width 0.03':-np.tanh((x-np.pi)/0.03),
 'sawtooth (discontinuity)':np.pi-x}
# make periodic fronts: use u=-tanh((x-pi)/w) tapered is not periodic; use periodic pair of fronts
def pair(w): return np.tanh(np.sin(x)/w)   # fronts at 0 and pi, periodic
profs['periodic fronts tanh(sin x/w), w=0.3']=pair(0.3); profs['periodic fronts w=0.03']=pair(0.03)
profs['square wave (jump)']=np.sign(np.sin(x))
for n,u in profs.items(): print('%-40s'%n,' '.join('K=%d: %.2e'%(K,trunc_err(u,K)) for K in (4,8,16,32,64)))
# decay law for the jump: error ~ K^{-1/2}
u=np.sign(np.sin(x)); e=[trunc_err(u,K) for K in (16,32,64,128)]; print('jump: ratios of successive errors (K doubled)',[round(e[i]/e[i+1],2) for i in range(3)],' (1/sqrt2 -> 1.41)')
# aliasing: pointwise square of a band-limited field on N points vs fine grid
for Ng in (16,24,32,64):
    K=8; rng=np.random.default_rng(0); a=np.zeros(Ng,complex)
    for kk in range(1,K+1): a[kk]=rng.normal()+1j*rng.normal(); a[-kk]=np.conj(a[kk])
    xg=np.arange(Ng)*2*np.pi/Ng; u=np.fft.ifft(a*Ng).real; sq=np.fft.fft(u**2)/Ng
    # exact spectrum of u^2 from fine grid
    Nf=256; af=np.zeros(Nf,complex); af[:K+1]=a[:K+1]; af[-K:]=a[-K:]; uf=np.fft.ifft(af*Nf).real; sqf=np.fft.fft(uf**2)/Nf
    ex=np.array([sqf[kk] for kk in range(0,Ng//2)]); err=np.linalg.norm(sq[:Ng//2]-ex[:Ng//2])/np.linalg.norm(ex[:Ng//2]); print('grid %3d points, u band-limited to |k|<=8: relative error of spectrum of u^2 (|k|<%d) %.2e'%(Ng,Ng//2,err))
