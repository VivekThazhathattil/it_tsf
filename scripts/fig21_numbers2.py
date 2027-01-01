"""More numbers quoted in ch21 (printed only)."""
import numpy as np
from scipy.stats import norm, binom
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.fft import dct
exec(open('fig21_codes_ber.py').read().split("fig,ax=plt=None")[0].replace("fs.save","#"))
for p in [0.01,0.02,0.05]: print('p',p,'hamming BER',sim_hamming(p,2000000),'rep3',binom.sf(1,3,p),'rep5',binom.sf(2,5,p),'word err',1-(1-p)**7-7*p*(1-p)**6)
# Golomb
q=0.05; m=int(np.ceil(-1/np.log2(1-q))); print('m',m)
r=np.arange(0,4000); P=(1-q)**r*q
def glen(r,m):
    b=int(np.ceil(np.log2(m))); cut=(1<<b)-m; qt=r//m; rem=r%m
    return qt+1+np.where(rem<cut,b-1,b)
print('bits/run',(P*glen(r,m)).sum(),'mean run+1',1/q,'bits/symbol',(P*glen(r,m)).sum()*q,'h',-q*np.log2(q)-(1-q)*np.log2(1-q))
# ECSQ low-rate gap
def ecsq(delta):
    k=np.arange(-int(12/delta),int(12/delta)+1); a=(k-0.5)*delta; b=(k+0.5)*delta; P=norm.cdf(b)-norm.cdf(a); ok=P>1e-300
    H=-(P[ok]*np.log2(P[ok])).sum(); lev=np.where(ok,(norm.pdf(a)-norm.pdf(b))/np.where(ok,P,1),0); return H,1-(P*lev**2).sum()
for d in [0.5,1,1.5,2,3,4]: H,D=ecsq(d); print('delta',d,'R',H,'D',D,'SNR',-10*np.log10(D),'gap dB',6.0206*H+10*np.log10(D),'RD bound D',2**(-2*H))
# bit allocation
rho=.95;N=8;C=rho**np.abs(np.subtract.outer(np.arange(N),np.arange(N)));T=dct(np.eye(N),norm='ortho',axis=0);v=np.diag(T@C@T.T);gm=np.exp(np.mean(np.log(v)));print('gm',gm,'alloc R=2',2+0.5*np.log2(v/gm))
# BPSK AWGN capacity and Eb/N0 limit
def Cb(snr):  # snr = Es/N0 *2 => sigma^2=1/snr, x=+-1
    s=1/np.sqrt(snr)
    f=lambda y: (lambda a,b: 0.5*(a*np.log2(2*a/(a+b))+b*np.log2(2*b/(a+b))) if False else 0)(0,0)
    g=lambda y: 0.5*(norm.pdf(y,1,s)*np.log2(2*norm.pdf(y,1,s)/(norm.pdf(y,1,s)+norm.pdf(y,-1,s)))+norm.pdf(y,-1,s)*np.log2(2*norm.pdf(y,-1,s)/(norm.pdf(y,1,s)+norm.pdf(y,-1,s))))
    return quad(g,-1-12*s,1+12*s,limit=400)[0]
for R in [0.5,0.25,0.75,1/3,0.9]:
    snr=brentq(lambda x:Cb(x)-R,0.01,50)  # snr=1/sigma^2=2Es/N0... Es=1, N0=2 sigma^2 -> Es/N0=snr/2
    ebn0=snr/2/R; print('R',R,'BPSK limit Eb/N0 dB',10*np.log10(ebn0),'Gauss limit',10*np.log10((2**(2*R)-1)/(2*R)))
# Viterbi example (7,5)
nxt=lambda s,b:(b<<1)|(s>>1); out=lambda s,b:[(b+(s>>1)+(s&1))%2,(b+(s&1))%2]
bits=[1,0,1,1,0,0]; s=0; tx=[]
for b in bits: tx.append(out(s,b)); s=nxt(s,b)
print('tx',tx)
rx=[list(t) for t in tx]; rx[1][0]^=1; rx[4][1]^=1; print('rx',rx)
pm={0:0}; hist=[]
for t,r in enumerate(rx):
    new={};bp={}
    for st,m in pm.items():
        for b in (0,1):
            ns=nxt(st,b); mm=m+sum(x!=y for x,y in zip(out(st,b),r))
            if ns not in new or mm<new[ns]: new[ns]=mm; bp[ns]=(st,b)
    pm=new; hist.append(bp); print(t,{format(k,'02b'):v for k,v in sorted(pm.items())})
st=0;dec=[]
for bp in reversed(hist): st,b=bp[st]; dec.append(b)
print('decoded',dec[::-1])
