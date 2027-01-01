import numpy as np
from scipy.stats import binom
from scipy.special import gammaln
l2=np.log2
h=lambda p:-p*l2(p)-(1-p)*l2(1-p)
# Q774: p=.01,n=10,eps=.02
p,n,eps=0.01,10,0.02;H=h(p)
k=np.arange(n+1);info=(k*-l2(p)+(n-k)*-l2(1-p))/n
print("H",H,"info k=0..2",info[:3],"typical k:",k[abs(info-H)<=eps],"P(0^n)",(1-p)**n)
# a case with nonempty typical set: n=100
n=100;k=np.arange(n+1);info=(k*-l2(p)+(n-k)*-l2(1-p))/n
t=abs(info-H)<=0.02;print("n=100 typical k",k[t],"P(A)",binom.pmf(k[t],n,p).sum())
# Q775: Bern(.1) model, data p=.2
q=0.2;pm=0.1
print("H(.1)",h(pm),"cross",-q*l2(pm)-(1-q)*l2(1-pm),"ell for all zeros",-l2(1-pm))
n=100;print("typical k for eps=.1 under .1:",[kk for kk in range(n+1) if abs((kk*-l2(pm)+(n-kk)*-l2(1-pm))/n-h(pm))<=.1][::6])
# Q783 uniform on 3 symbols
print("log2 3",l2(3),"sum -log p =",3*l2(3))
# strong typicality: 10 symbols of delta .1 for p=(.5,.25,.25): eps = delta*sum(-log p)
print("eps bound",0.1*(1+2+2))
# Q786
pm=0.1;n=100
for kk in (10,30):
  qq=kk/n;D=qq*l2(qq/pm)+(1-qq)*l2((1-qq)/(1-pm))
  lg=(gammaln(n+1)-gammaln(kk+1)-gammaln(n-kk+1))/np.log(2)
  print(kk,"D",D,"nH(q)",n*h(qq),"log2|T|",lg,"log2 P exact",l2(binom.pmf(kk,n,pm)),"-nD",-n*D,"log2 p(x^n)",-n*(h(qq)+D),"-> check",kk*l2(pm)+(n-kk)*l2(1-pm))
# Q785 BSC .1 uniform
print("H(X|Y)",h(.1),"I",1-h(.1),"n*I",100*(1-h(.1)),"H(XY)",1+h(.1))
# Q798
n=100;pm=0.1;kt=np.arange(7,14);PA=binom.pmf(kt,n,pm).sum();sz=binom.pmf(kt,n,pm)*0+np.array([np.exp(gammaln(n+1)-gammaln(a+1)-gammaln(n-a+1)) for a in kt])
L=np.log2(sz.sum());print("PA",PA,"log2|A|",L,"idx bits",np.ceil(L))
b=np.ceil(L);print("E len variable",1+PA*b+(1-PA)*n,"per sym",(1+PA*b+(1-PA)*n)/n,"nH",n*h(pm))
# Shannon lengths expected
kk=np.arange(n+1);pk=binom.pmf(kk,n,pm);lens=np.ceil(-(kk*l2(pm)+(n-kk)*l2(1-pm)));print("Shannon E len",(pk*lens).sum())
n=1000;kk=np.arange(n+1);pk=binom.pmf(kk,n,pm);lens=np.ceil(-(kk*l2(pm)+(n-kk)*l2(1-pm)));print("n=1000 Shannon",(pk*lens).sum()/n)
