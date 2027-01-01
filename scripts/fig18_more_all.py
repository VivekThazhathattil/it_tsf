"""Extra figures for chapter 18: half-duplex relay, interference regime comparison, Wyner cellular model, multi-hop chains, cooperative diversity."""
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.integrate import quad
C=lambda x:0.5*np.log2(1+x)
# A: half-duplex vs full-duplex DF, relay on the line source-destination, path loss exponent 3, S_SD=10
Ssd=10.; d=np.linspace(0.05,0.95,181); Ssr=Ssd/d**3; Srd=Ssd/(1-d)**3
def hd(a,b):
    ts=np.linspace(0.001,0.999,999); return np.max(np.minimum(ts*C(a),ts*C(Ssd)+(1-ts)*C((np.sqrt(Ssd)+np.sqrt(b))**2)))
fd=np.minimum(C(Ssr),C((np.sqrt(Ssd)+np.sqrt(Srd))**2)); HD=np.array([hd(a,b) for a,b in zip(Ssr,Srd)])
fig,ax=plt.subplots(figsize=(5.0,3.4))
ax.plot(d,fd,'k-',label='full-duplex DF'); ax.plot(d,HD,'r--',label='half-duplex DF, optimised $t$'); ax.plot(d,np.full_like(d,C(Ssd)),'b-.',label='direct link')
ax.set_xlabel('relay position $d$ (fraction of the S--D distance)'); ax.set_ylabel('rate (bit/use)'); ax.set_ylim(1.0,3.7); ax.legend(fontsize=7,loc='lower center')
fs.save(fig,'ch18_more_hd',params=dict(Ssd=Ssd,exponent=3))
i=np.argmin(abs(d-0.5)); print('A d=.5',Ssr[i],fd[i],HD[i],C(Ssd))
ts=np.linspace(0.001,0.999,9999); a,b=80.,80.; f=np.minimum(ts*C(a),ts*C(Ssd)+(1-ts)*C((np.sqrt(Ssd)+np.sqrt(b))**2)); print('t*',ts[f.argmax()],f.max())
for dd in (0.2,0.8):
    j=np.argmin(abs(d-dd)); print('A d',dd,fd[j],HD[j])
print('best HD d',d[HD.argmax()],HD.max(),'best FD',d[fd.argmax()],fd.max())
# B: regime comparison
S=100.; Idb=np.linspace(-10,45,300); I=10**(Idb/10)
tin=2*C(S/(1+I)); tdma=C(2*S)*np.ones_like(I); dec=np.minimum(np.minimum(2*C(S),2*C(I)),C(S+I))
fig,ax=plt.subplots(figsize=(5.0,3.4))
ax.plot(Idb,tin,'k-',label='treat interference as noise'); ax.plot(Idb,tdma,'r--',label='time sharing (TDMA)'); ax.plot(Idb,dec,'b-.',label='each receiver decodes both')
ax.plot(Idb,np.full_like(I,2*C(S)),'g:',label='no interference $2\\,C(S)$')
ax.set_xlabel('interference-to-noise ratio $I$ (dB)'); ax.set_ylabel('sum rate (bit/use)'); ax.legend(fontsize=7,loc='upper right'); ax.set_ylim(0,9.5)
fs.save(fig,'ch18_more_regimes',params=dict(S=S))
for x in (0,10,20,30,40): j=np.argmin(abs(Idb-x)); print('B',x,tin[j],tdma[j],dec[j])
print('B tdma',C(2*S),'2C(S)',2*C(S)); 
from scipy.optimize import brentq
print('cross tin/tdma dB',10*np.log10(brentq(lambda I_:2*C(S/(1+I_))-C(2*S),0.1,S)),'cross tdma/dec dB',10*np.log10(brentq(lambda I_:C(S+I_)-C(2*S),1,1e4)),'dec=2C(S) at',10*np.log10(S*(1+S)))
# C: Wyner linear cellular model
def joint(P,al): return quad(lambda th:C(P*(1+2*al*np.cos(2*np.pi*th))**2),0,1)[0]
def single(P,al): return C(P/(1+2*al**2*P))
M=64
def joint_ring(P,al,M=M):
    k=np.arange(M); lam=1+2*al*np.cos(2*np.pi*k/M); return np.mean(C(P*lam**2))
# direct check via matrix
P,al=10.,0.5
H=np.eye(M)+al*(np.roll(np.eye(M),1,0)+np.roll(np.eye(M),-1,0)); chk=0.5*np.linalg.slogdet(np.eye(M)+P*H@H.T)[1]/np.log(2)/M
print('C check',chk,joint_ring(P,al),joint(P,al),single(P,al))
Pdb=np.linspace(0,30,100); Pl=10**(Pdb/10)
fig,ax=plt.subplots(1,2,figsize=(6.8,3.2))
for al,ls,c in [(0.3,LS[0],'k'),(0.5,LS[1],'r'),(0.8,LS[2],'b')]:
    ax[0].plot(Pdb,[joint(p,al) for p in Pl],color=c,ls=ls,label='joint, $\\alpha=%.1f$'%al); ax[0].plot(Pdb,[single(p,al) for p in Pl],color=c,ls=ls,lw=.8,alpha=.9)
ax[0].set_xlabel('SNR $P/N$ per user (dB)'); ax[0].set_ylabel('rate per cell (bit/use)'); ax[0].legend(fontsize=7,loc='upper left')
als=np.linspace(0,1,100)
for p,ls,c in [(10,LS[0],'k'),(100,LS[1],'r')]:
    ax[1].plot(als,[joint(p,a_) for a_ in als],color=c,ls=ls,label='joint, $P/N=%d$'%p); ax[1].plot(als,[single(p,a_) for a_ in als],color=c,ls=ls,lw=.8,alpha=.9)
ax[1].set_xlabel('neighbour gain $\\alpha$'); ax[1].set_ylabel('rate per cell (bit/use)'); ax[1].set_ylim(0.1,4.2); ax[1].legend(fontsize=7,loc='upper right')
fig.tight_layout(); fs.save(fig,'ch18_more_wyner',params=dict(M=M))
for al in (0.3,0.5,0.8): print('C',al,joint(10,al),single(10,al),joint(100,al),single(100,al))
# D: multi-hop chain
ns=np.arange(1,31); fig,ax=plt.subplots(figsize=(5.0,3.4))
for S_,c,ls in [(10,'k',LS[0]),(100,'r',LS[1])]:
    snr=1/((1+1/S_)**ns-1); ax.plot(ns,C(snr),color=c,ls=ls,label='AF, per-hop $S=%d$'%S_); ax.plot(ns,np.full(len(ns),C(S_)),color=c,ls=LS[3],lw=.9,label='DF (codeword), $S=%d$'%S_)
    print('D',S_,[(n,snr[n-1],C(snr[n-1])) for n in (1,2,5,10,20)],C(S_))
ax.set_xlabel('number of hops $n$'); ax.set_ylabel('rate (bit/use)'); ax.set_ylim(0,5.2); ax.legend(fontsize=7,loc='upper right')
fs.save(fig,'ch18_more_chain',params=dict(S=[10,100]))
h=lambda p:-p*np.log2(p)-(1-p)*np.log2(1-p); pn=lambda p,n:(1-(1-2*p)**n)/2; print('BSC cascade',pn(.01,10),1-h(pn(.01,10)),1-h(.01))
# E: cooperative diversity, Rayleigh
rng=np.random.default_rng(3); Rt=1.0; N=4_000_000; sdb=np.arange(0,33,4); out=[]
for s in sdb:
    rho=10**(s/10); g=rng.exponential(size=(3,N)); gsd,gsr,grd=g
    direct=np.mean(np.log2(1+rho*gsd)<Rt)
    ok=0.5*np.log2(1+rho*gsr)>=Rt
    coop=np.where(ok,0.5*np.log2(1+rho*(gsd+grd))<Rt,0.5*np.log2(1+2*rho*gsd)<Rt).mean()
    fixed=(0.5*np.log2(1+rho*(gsd+grd))<Rt).mean()|0 if False else np.mean((~ok)|(0.5*np.log2(1+rho*(gsd+grd))<Rt))
    out.append((direct,coop,fixed))
out=np.array(out); print('E',np.c_[sdb,out])
fig,ax=plt.subplots(figsize=(5.0,3.4))
ax.semilogy(sdb,out[:,0],'k-o',ms=3,label='direct (1 slot)'); ax.semilogy(sdb,out[:,2],'r--s',ms=3,label='fixed DF'); ax.semilogy(sdb,out[:,1],'b-.^',ms=3,label='selective DF')
x=np.array([24,32]); ax.semilogy(x,out[6,0]*10**(-(x-24)/10),'k:',lw=.8); ax.semilogy(x,out[6,1]*10**(-2*(x-24)/10),'k:',lw=.8)
ax.text(26,6e-4,'slope $-1$',fontsize=7); ax.text(26,1e-6,'slope $-2$',fontsize=7)
ax.set_xlabel('average SNR $\\rho$ (dB)'); ax.set_ylabel('outage probability'); ax.legend(fontsize=7,loc='lower left'); ax.set_ylim(1e-7,1)
fs.save(fig,'ch18_more_coop',params=dict(R=Rt,N=N))
