import numpy as np
from scipy.stats import norm, binom
from scipy.optimize import minimize_scalar
H=lambda x:0. if x in(0,1) else -x*np.log2(x)-(1-x)*np.log2(1-x)
p=0.11;q=0.2
print("Q1076",p+q*(1-2*p),H(p+q*(1-2*p)),H(p+q*(1-2*p))-H(p),1-H(p))
for qq in (0.1,0.3,0.5): print(qq,H(p+qq*(1-2*p))-H(p))
# Z channel: 0->0 always, 1->0 w.p. pz
pz=0.5
f=lambda a:-(H((1-pz)*a)-a*H(pz))
r=minimize_scalar(f,bounds=(0,1),method='bounded');print("Z",-r.fun,r.x,np.log2(1+(1-pz)*pz**(pz/(1-pz))),1/(1+ (1-pz)*pz**(pz/(1-pz))*0+0))
print("Z closed form a*=",1/((1-pz)*(1+2**(H(pz)/(1-pz)))))
print("BSC0.1",1-H(0.1),"BEC0.1",0.9,"AWGN snr1",.5*np.log2(2),"snr10",.5*np.log2(11))
# BPSK
for db in (0,4,6.8):
    eb=10**(db/10);pp=norm.sf(np.sqrt(2*eb));print("BPSK",db,pp,1-H(pp))
print("Eb/N0 for p=0.11:",(norm.isf(0.11)**2/2),10*np.log10(norm.isf(0.11)**2/2))
# Hamming
for pp in (0.01,0.11):
    print("ham",pp,1-(1-pp)**7-7*pp*(1-pp)**6)
# repetition/parity on BEC
e=0.1
for n in (3,8):print("rep",n,e**n,"pc",n,1-(1-e)**n-n*e*(1-e)**(n-1),(n-1)/n)
print("BEC c>BSC: eps<H(p)",H(0.11),H(0.05),H(0.01))
# finite blocklength BEC
e=0.1;n=1000;eta=1e-3;V=e*(1-e)
print("normal approx R*",1-e-np.sqrt(V/n)*norm.isf(eta))
ks=np.arange(0,n+1);ok=[k for k in ks if binom.cdf(k-1,n,1-e)<=eta];print("exact MDS-type kmax",max(ok),max(ok)/n)
for n in (100,1000,10000):
  print(n,1-e-np.sqrt(V/n)*norm.isf(eta), max(k for k in range(n+1) if binom.cdf(k-1,n,1-e)<=eta)/n)
# noise patterns
print(2**(100*H(0.11)))
# Q1090 packets
print(1000/0.9,1020/0.9)
print("Q1072 prob",0.1**1*0.9**4)
print("BEC 1-H check eps=H(0.11) vs 0.5")
