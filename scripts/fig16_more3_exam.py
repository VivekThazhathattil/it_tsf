"""Round-3 figures for chapter 16: exam-style MAC and BC, probe fusion centre, ALOHA vs MAC, MAC outage."""
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.optimize import brentq
C=lambda x:0.5*np.log2(1+x)
# A: Gaussian MAC SNR 15, 3
P1,P2=15.,3.; S=C(P1+P2); a,b=C(P1),C(P2)
cA=(C(P1/(1+P2)),b); cB=(a,C(P2/(1+P1)))
print('A: C1,C2,Csum',a,b,S,'cornerA',cA,sum(cA),'cornerB',cB,sum(cB))
# equal rate: R=S/2 must be <= min(a,b)? 
print('equal rate', S/2, 'b=',b)
# symmetric rate max: min(b, S/2)
print('max symmetric',min(b,S/2))
test=(1.2,0.7); print('test in region?',test[0]<=a,test[1]<=b,sum(test)<=S, sum(test))
test2=(1.5,0.9); print('test2',test2[0]<=a,test2[1]<=b,sum(test2),S)
print('TIN',C(P1/(1+P2)),C(P2/(1+P1)))
fig,ax=plt.subplots(figsize=(4.8,3.8))
pts=[(0,0),(a,0),cB,cA,(0,b),(0,0)]
ax.fill(*zip(*[(0,0),(a,0),(a,S-a),(S-b,b),(0,b)]),color='0.92'); ax.plot(*zip(*[(0,0),(a,0),(a,S-a),(S-b,b),(0,b),(0,0)]),'k-')
ax.plot([a,S-b],[S-a,b],'k-')
ax.plot(*zip(*[(0,S),(S,0)]),'r--',lw=1)
ax.plot(*cA,'ro'); ax.plot(*cB,'bs')
ax.plot(*test,'k^'); ax.plot(*test2,'kx',ms=7)
ax.plot([0,S/2],[0,S/2],'g:',lw=1)
ax.text(cA[0]-.12,cA[1]+.1,'$\\mathrm{A}$',color='r'); ax.text(cB[0]-.05,cB[1]+.12,'$\\mathrm{B}$',color='b')
ax.text(test[0]-.1,test[1]-.2,'$T_1$',fontsize=8); ax.text(test2[0]+.04,test2[1]+.04,'$T_2$',fontsize=8)
ax.set_xlim(0,2.3); ax.set_ylim(0,1.3); ax.set_xlabel('$R_1$ (bit per use)'); ax.set_ylabel('$R_2$ (bit per use)')
fs.save(fig,'ch16_more3_macexam',params=dict(P1=P1,P2=P2))
# B: Gaussian BC P/N1=15, P/N2=3
Pn1,Pn2=15.,3.
R1=lambda al:C(al*Pn1); R2=lambda al:C((1-al)*Pn2/(al*Pn2+1))
al=np.linspace(0,1,400)
a0=(Pn2-1)/(2*Pn2)  # alpha with R2=0.5: (1-a)Pn2 = a Pn2+1 -> a=(Pn2-1)/(2Pn2)
print('B: alpha*',a0,'R1',R1(a0),'R2',R2(a0))
lam=0.5/C(Pn2); print('TDMA lam',lam,'R1',(1-lam)*C(Pn1))
print('single',C(Pn1),C(Pn2))
# FDMA: bandwidth fraction f to user 1, noise power scaled, power P: SNR/f
fr=lambda f:(f*C(Pn1/f),(1-f)*C(Pn2/(1-f)))
f2=brentq(lambda f:(1-f)*C(Pn2/(1-f))-0.5,0.01,0.99); print('FDMA f',f2,'R1',f2*C(Pn1/f2))
# NOMA gain at far-user target
fig,ax=plt.subplots(figsize=(4.8,3.8))
ax.plot(R1(al),R2(al),'k-',label='superposition')
ax.plot([0,C(Pn1)],[C(Pn2),0],'r--',label='TDMA')
ax.plot(R1(a0),R2(a0),'ko'); ax.axhline(0.5,color='g',ls=':',lw=1)
ax.plot((1-lam)*C(Pn1),0.5,'rs')
ax.set_xlabel('$R_1$ (bit per use)'); ax.set_ylabel('$R_2$ (bit per use)'); ax.legend(frameon=False,fontsize=8,loc='upper right')
ax.set_xlim(0,2.1); ax.set_ylim(0,1.1)
fs.save(fig,'ch16_more3_bcexam',params=dict(P1=Pn1,P2=Pn2))
# C: fusion centre: K probes
W=1.0 # MHz; rates in Mbit/s
r=0.08; s=5.
K=np.arange(1,161)
macs=W*np.log2(1+K*s); tdma=np.full(K.shape,W*np.log2(1+s)); dem=K*r
Kmac=brentq(lambda k:W*np.log2(1+k*s)-k*r,2,1000); Ktd=W*np.log2(1+s)/r
print('C: Kmax MAC',Kmac,'TDMA',Ktd,'sum cap at 16',W*np.log2(1+16*s),'tdma',W*np.log2(1+s),'dem16',16*r)
# per-probe at K=16 with FDMA = W/K log2(1+K s)
print('FDMA per probe K=16',W/16*np.log2(1+16*s))
# near far: SIC with equal-rate: powers needed for K=16 each r=0.08: total power T: W log2(1+T)=16r -> T
T=2**(16*r/W)-1; print('T needed (units N) K=16',T,'per probe',T/16)
# TIN equal: each rate R=r/W bits per Hz (per real sample 0.5*r/W*... ) use W log2(1+p/(1+(K-1)p))
rr=r/W
pTIN=(2**rr-1)/(1-(K[15]-1)*(2**rr-1)) if 1-(15)*(2**rr-1)>0 else np.nan
print('TIN power per probe K=16',pTIN)
fig,ax=plt.subplots(figsize=(4.8,3.6))
ax.plot(K,macs,'k-',label='MAC sum capacity = FDMA')
ax.plot(K,tdma,'r--',label='TDMA, peak power fixed')
ax.plot(K,dem,'b-.',label='demand $Kr$')
ax.plot([Kmac],[Kmac*r],'ko'); ax.plot([Ktd],[Ktd*r],'rs')
ax.set_xlabel('number of probes $K$'); ax.set_ylabel('Mbit/s'); ax.legend(frameon=False,fontsize=8,loc='upper left'); ax.set_xlim(0,160); ax.set_ylim(0,13)
fs.save(fig,'ch16_more3_fusion',params=dict(W=W,r=r,s=s))
# D: ALOHA vs SIC
from math import factorial
G=np.linspace(0,6,400)
def thr(G,km): return sum(k*np.exp(-G)*G**k/factorial(k) for k in range(1,km+1))
fig,ax=plt.subplots(figsize=(4.8,3.6))
for km,c,ls in [(1,'k','-'),(2,'r','--'),(3,'b','-.')]:
    ax.plot(G,thr(G,km),color=c,ls=ls,label='up to %d packets decodable'%km); print('kmax',km,'max thr',thr(G,km).max(),'at G',G[thr(G,km).argmax()])
ax.set_xlabel('offered load $G$ (packets per slot)'); ax.set_ylabel('throughput (packets per slot)'); ax.legend(frameon=False,fontsize=8); ax.set_ylim(0,1.6)
fs.save(fig,'ch16_more3_aloha',params={})
s0=15.;R=1.
for k in range(1,6): print('k',k,'Csum',C(k*s0),'need',k*R, C(k*s0)>=k*R)
# E: outage
rng=np.random.default_rng(1); n=400000
def outage(rho,R1,R2,n=n):
    x1=rng.exponential(rho,n); x2=rng.exponential(rho,n)
    out=(C(x1)<R1)|(C(x2)<R2)|(C(x1+x2)<R1+R2); return out.mean()
def outage_exact(rho,R1,R2):
    t1,t2,ts=2**(2*R1)-1,2**(2*R2)-1,2**(2*(R1+R2))-1
    # P(x1>=t1,x2>=t2,x1+x2>=ts) ; with exp mean rho
    from scipy.integrate import quad
    f=lambda x1:np.exp(-x1/rho)/rho*np.exp(-max(t2,ts-x1)/rho)
    return 1-quad(f,t1,np.inf,limit=200)[0]
print('E: rho=10 R=0.5,0.5: MC',outage(10,.5,.5),'exact',outage_exact(10,.5,.5))
rhos=10**(np.arange(0,41,2)/10)
o_mac=[outage_exact(r_,.5,.5) for r_ in rhos]
# orthogonal TDMA half-time each: needs 2*R per slot on own channel: C(x)>=2R  prob
o_tdma=[1-np.exp(-(2**(2*1.0)-1)/r_)**2 for r_ in rhos]
# single user outage R=0.5
o_single=[1-np.exp(-(2**1-1)/r_) for r_ in rhos]
fig,ax=plt.subplots(figsize=(4.8,3.6))
ax.loglog(10*np.log10(rhos),o_mac,'k-',label='MAC, joint decoding'); ax.loglog(10*np.log10(rhos),o_tdma,'r--',label='TDMA')
ax.loglog(10*np.log10(rhos),o_single,'b-.',label='one user alone')
ax.loglog(10*np.log10(rhos),[2*(1-np.exp(-1/r_)) for r_ in rhos],'g:',label='union bound $2P(x<1)$')
ax.set_xscale('linear'); ax.set_xlabel('average SNR $\\rho$ (dB)'); ax.set_ylabel('outage probability'); ax.legend(frameon=False,fontsize=8)
fs.save(fig,'ch16_more3_outage',params=dict(R1=.5,R2=.5))
for rd in [0,10,20,30]:
    r_=10**(rd/10); print(rd,outage_exact(r_,.5,.5),1-np.exp(-(2**2-1)/r_)**2,1-np.exp(-1/r_))
