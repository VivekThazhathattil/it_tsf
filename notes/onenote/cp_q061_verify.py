import numpy as np
from scipy.stats import norm
from scipy.integrate import quad
l2e=np.log2(np.e)
snr=1.0;C=0.5*np.log2(1+snr);V=snr*(snr+2)/(2*(1+snr)**2)*l2e**2
for n,eps in [(100,1e-3),(1000,1e-3),(1000,1e-6),(10000,1e-3)]:
    R=C-np.sqrt(V/n)*norm.isf(eps)+np.log2(n)/(2*n);print('NA',n,eps,'C',C,'V',V,'R',R,'R/C',R/C)
print('Qinv',norm.isf(1e-3),norm.isf(1e-6))
for N in [100,1000,1e4]:
    a=norm.isf(0.5/N);print('N',N,'a(sigma)',a,'papr dB',10*np.log10(a**2))
for A in [2,3,4]:
    f=lambda x:(x-A)**2*2*norm.pdf(x);d=quad(f,A,np.inf)[0];print('clip',A,'sigma: distortion power',d,'rel',d,'SDR dB',-10*np.log10(d),'P(clip)',2*norm.sf(A))
# parallel
N=np.array([1,2,4.]);P=np.array([2,2,2.]);print('fixed',0.5*np.log2(1+P/N).sum())
P=6;nu=(P+N.sum())/3;Pi=nu-N;print('nu',nu,Pi,0.5*np.log2(1+Pi/N).sum(), 1.5*np.log2(nu)-0.5*np.log2(N.prod()))
# unequal alternative (6,0,0)
print('all in ch1',0.5*np.log2(1+6/1))
# correlated inputs same total power: random cov
rng=np.random.default_rng(0);best=0
for _ in range(20000):
    A=rng.normal(size=(3,3));K=A@A.T;K*=6/np.trace(K)
    c=0.5*np.log2(np.linalg.det(np.eye(3)+K@np.diag(1/N)));best=max(best,c)
print('best random corr',best)
print(2.0**500,2.0**50)
