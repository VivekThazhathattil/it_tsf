import numpy as np, zlib, math, itertools
from scipy.special import gammaln
from scipy.stats import binom
h=lambda p:-p*np.log2(p)-(1-p)*np.log2(1-p)
lb=lambda n,k:(gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1))/np.log(2)
rng=np.random.default_rng(1)
# Q1008 Markov type class size (first order, binary): prod of binomials vs n*H(X2|X1)
n=2000;P=np.array([[.9,.1],[.3,.7]]);x=[0]
for i in range(n-1):x.append(rng.random()<P[x[-1],1] and 1 or 0)
x=np.array(x);N=np.zeros((2,2),int)
for a,b in zip(x[:-1],x[1:]):N[a,b]+=1
ns=N.sum(1);Hc=sum(ns[s]*h(N[s,1]/ns[s]) for s in range(2))
lT=sum(lb(ns[s],N[s,1]) for s in range(2))
print("Q1008 log2|T|~",lT,"n*Hcond",Hc,"diff",Hc-lT,"0.5*log2 terms",sum(.5*np.log2(2*np.pi*ns[s]*(N[s,1]/ns[s])*(1-N[s,1]/ns[s])) for s in range(2)))
print("lossy R(0.3,0.1)=",h(.3)-h(.1),"h(.3)",h(.3),"h(.1)",h(.1))
# Q1010 universal test: false alarm for D(P_hat||Q)>eta, Q=Bern(.5)
D=lambda p,q:(0 if p==0 else p*np.log2(p/q))+(0 if p==1 else (1-p)*np.log2((1-p)/(1-q)))
n=200;eta=0.05;q=.5
ks=np.arange(n+1);Dk=np.array([D(k/n,q) for k in ks])
fa=binom.pmf(ks,n,q)[Dk>eta].sum();print("Q1010 n=200 eta=.05 FA",fa,"2^-n eta",2**(-n*eta))
for n in (200,1000,5000):
    ks=np.arange(n+1);Dk=np.array([D(k/n,q) for k in ks]);fa=binom.pmf(ks,n,q)[Dk>eta].sum();print(n,-np.log2(fa)/n,"eta",eta)
R=.7;print("D(R||Q)",D(R,q))
n=200;ks=np.arange(n+1);Dk=np.array([D(k/n,q) for k in ks]);miss=binom.pmf(ks,n,R)[Dk<=eta].sum();print("miss n=200",miss)
for n in (200,1000,5000):
    ks=np.arange(n+1);Dk=np.array([D(k/n,q) for k in ks]);m=binom.pmf(ks,n,R)[Dk<=eta].sum();print(n,-np.log2(m)/n)
# exponent min D(P||R) over D(P||Q)<=eta
ps=np.linspace(1e-4,1-1e-4,200001);ok=np.array([D(p,q) for p in ps])<=eta;print("miss exponent",min(D(p,R) for p in ps[ok][::50]))
# Q1012
print("Q1012 R(.11)=",1-h(.11))
# Q1014 
p=.2;print("H",h(p))
def lz78(s):
    d={'':0};w='';c=0
    for ch in s:
        if w+ch in d:w+=ch
        else:d[w+ch]=len(d);c+=1;w=''
    return c+(1 if w else 0)
for n in (10**4,10**5,10**6):
    s=''.join('1' if r<p else '0' for r in rng.random(n));c=lz78(s);print("LZ78",n,c*(np.log2(c)+1)/n)
print("pair Huffman",(1*.64+2*.16+3*.16+3*.04)/2)
# Q1015
rho=.95
for N in (2,8,64):
    C=rho**np.abs(np.subtract.outer(range(N),range(N)));ev=np.linalg.eigvalsh(C);print("N",N,"KLT gain",1/np.exp(np.mean(np.log(ev))),10*np.log10(1/np.exp(np.mean(np.log(ev)))))
print("pred gain",1/(1-rho**2),10*np.log10(1/(1-rho**2)))
print("1.53dB",10*np.log10(np.pi*np.e/6),.5*np.log2(np.pi*np.e/6))
# Q1019
for dl in (4,8,16):
    mse=dl**2/12;print("step",dl,"MSE",mse,"PSNR",10*np.log10(255**2/mse))
print("6.02dB/bit",10*np.log10(4))
# Q1020
txt=open('C:/Users/tvivek/it_tsf/notes/COMPRE_BRIEF.md','rb').read()*1
import glob
t=b''.join(open(f,'rb').read() for f in glob.glob('C:/Users/tvivek/it_tsf/chapters/ch01*.tex'));print("text",len(t),len(zlib.compress(t,9))/len(t))
xx=np.linspace(0,1,2**18);f=(np.sin(2*np.pi*3*xx)+.3*np.sin(2*np.pi*17*xx)+.01*rng.standard_normal(xx.size)).astype(np.float32)
print("float32 lossless",len(zlib.compress(f.tobytes(),9))/f.nbytes)
step=1e-2;qf=np.round(f/step).astype(np.int16);print("int16 quantised",len(zlib.compress(qf.tobytes(),9))/f.nbytes,"maxerr",np.abs(qf*step-f).max())
d=np.diff(np.concatenate([[0],qf])).astype(np.int16);print("delta+quantised",len(zlib.compress(d.tobytes(),9))/f.nbytes)
# Q1021
print("raw 1080p30",1920*1080*24*30/1e6,"Mbit/s")
x=np.array([52,55,61,66,70,61,64,73.]);from scipy.fft import dct
X=dct(x-x.mean()*0,norm='ortho');Q=np.round(X/10);print(X.round(1),Q)
s=bytes(rng.integers(0,4,100000,dtype=np.uint8));print("deflate 4 symbols",len(zlib.compress(s,9))/len(s),"entropy 2bit/8=0.25")
