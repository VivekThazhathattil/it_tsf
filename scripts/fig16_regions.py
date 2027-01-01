"""Capacity-region figures for chapter 16 (multiple access and broadcast channels). Rates in bits per channel use."""
import numpy as np, figstyle as fs
from figstyle import plt, LS
C=lambda x:0.5*np.log2(1+x)
h=lambda p:-np.where(p>0,p*np.log2(np.where(p>0,p,1)),0)-np.where(p<1,(1-p)*np.log2(np.where(p<1,1-p,1)),0)
def pent(a,b,s,ax,**kw):  # region R1<=a,R2<=b,R1+R2<=s
    x=[0,min(a,s),a,s-b if s-b>=0 else 0,0]; 
    pts=[(0,0),(a,0),(a,s-a),(s-b,b),(0,b)]
    ax.plot(*zip(*(pts+[pts[0]])),**kw)
# ---- binary adder
fig,ax=plt.subplots(figsize=(4.4,3.6))
pts=[(0,0),(1,0),(1,.5),(.5,1),(0,1),(0,0)]
ax.fill(*zip(*pts),color='0.9'); ax.plot(*zip(*pts),'k-',label='capacity region (sum $=1.5$)')
ax.plot([0,1],[1,0],'r--',label='one user at a time (sum $=1$)')
for p,t in [((1,.5),'A $(1,\\frac{1}{2})$'),((.5,1),'B $(\\frac{1}{2},1)$')]: ax.plot(*p,'ko'); ax.annotate(t,p,(p[0]+.03,p[1]+.03))
ax.plot([0,1],[1,0],'r--'); ax.set_xlabel('$R_1$ (bit/use)'); ax.set_ylabel('$R_2$ (bit/use)'); ax.set_xlim(0,1.25); ax.set_ylim(0,1.25); ax.legend(loc='upper right',fontsize=7)
fs.save(fig,'ch16_binadder',params=dict(channel='Y=X1+X2 binary adder'))
# ---- gated MAC: Y=X1 if X2=0, Y=erasure if X2=1 ; union of rectangles (pentagons)
fig,ax=plt.subplots(figsize=(4.6,3.8))
p2s=np.linspace(0,1,201); r1=np.linspace(0,1,400); best=np.zeros_like(r1)
for p2 in p2s[::20]:
    a=1-p2; b=float(h(np.array(p2))); ax.plot([0,a,a,0],[b,b,0,0],color='0.7',lw=.7)
    ax.plot(a,b,'o',color='0.4',ms=3)
for p2 in p2s:
    a=1-p2; b=float(h(np.array(p2))); best=np.maximum(best,np.where(r1<=a,b,0))
ax.plot(r1,best,'k-',label='union over $p_2$, $p_1=\\frac{1}{2}$')
ax.set_xlabel('$R_1$ (bit/use)'); ax.set_ylabel('$R_2$ (bit/use)'); ax.legend(fontsize=7,loc='upper right'); ax.set_xlim(0,1.05); ax.set_ylim(0,1.3)
fs.save(fig,'ch16_gated_region',params=dict(channel='Y=X1 if X2=0 else erasure'))
# ---- Gaussian MAC
P1,P2=10.,4.
fig,ax=plt.subplots(figsize=(5.2,4.0))
a,b,s=C(P1),C(P2),C(P1+P2)
pts=[(0,0),(a,0),(a,s-a),(s-b,b),(0,b),(0,0)]
ax.fill(*zip(*pts),color='0.92'); ax.plot(*zip(*pts),'k-',label='capacity region')
lam=np.linspace(1e-4,1-1e-4,400); ax.plot(lam*C(P1/lam),(1-lam)*C(P2/(1-lam)),'r--',label='FDMA (bandwidth split $\\lambda$)')
ax.plot([0,C(2*P1)/2*1],[0,0]); 
t=np.linspace(1e-4,1-1e-4,200); 
# TDMA with power boost P/t during active slot (average power kept)
ax.plot(t*C(P1/t),(1-t)*C(P2/(1-t+1e-12)),'b:',lw=2,label='TDMA, full power in own slot')
ax.plot([C(2*P1)/2],[C(2*P2)/2],'ms',ms=6,label='equal-time/bandwidth split')
ax.plot([a,s-b],[s-a,b],'ko'); ax.annotate('A: user 1 decoded last',(a,s-a),(1.0,0.12),fontsize=7,arrowprops=dict(arrowstyle='->',lw=.5)); ax.annotate('B: user 1 decoded first',(s-b,b),(0.05,0.55),fontsize=7,arrowprops=dict(arrowstyle='->',lw=.5)); lt=P1/(P1+P2); ax.plot(lt*C(P1/lt),(1-lt)*C(P2/(1-lt)),'r*',ms=9)
ax.set_xlabel('$R_1$ (bit/use)'); ax.set_ylabel('$R_2$ (bit/use)'); ax.set_xlim(0,2); ax.set_ylim(0,1.7); ax.legend(fontsize=7,loc='upper right')
fs.save(fig,'ch16_gmac',params=dict(P1=P1,P2=P2,N=1))
# ---- sum rate vs number of users and loss of equal-split FDMA
fig,(ax,ax2)=plt.subplots(1,2,figsize=(8.6,3.3)); K=np.arange(1,31); snr=10.
ax.plot(K,C(K*snr),'k-',label='joint decoding / optimal orthogonal split')
ax.plot(K,K*C(snr/(1+(K-1)*snr)),'b-.',label='treat all other users as noise')
ax.plot(K,C(snr)*np.ones_like(K),'r--',label='one user alone')
ax.set_xlabel('number of users $K$ (each with SNR $=10$ dB)'); ax.set_ylabel('sum rate (bit/use)'); ax.legend(fontsize=7)
dB=np.linspace(-20,0,200); p2=10.*10**(dB/10); cap=C(10.+p2); eq=0.5*C(2*10.)+0.5*C(2*p2)
ax2.plot(dB,cap-eq,'k-',label='$P_1=10$ (10 dB), $P_2$ varied'); ax2.plot(dB,cap-0.5*C(2*10.)*0-(C(10.)*0),'w',alpha=0)
cap100=C(100.+100*10**(dB/10)); eq100=0.5*C(2*100.)+0.5*C(2*100*10**(dB/10)); ax2.plot(dB,cap100-eq100,'r--',label='$P_1=100$ (20 dB), $P_2$ varied')
ax2.set_xlabel('$P_2/P_1$ (dB)'); ax2.set_ylabel('sum-rate loss of equal split (bit/use)'); ax2.legend(fontsize=7)
fs.save(fig,'ch16_sumK',params=dict(snr=snr))
print('loss at -4dB: ',(C(10+4)-0.5*C(20)-0.5*C(8)))
# ---- fading MAC
rng=np.random.default_rng(1); M=400000; g1=rng.exponential(size=M); g2=rng.exponential(size=M)
fig,ax=plt.subplots(figsize=(5.0,3.8))
a,b,s=C(P1),C(P2),C(P1+P2); pts=[(0,0),(a,0),(a,s-a),(s-b,b),(0,b),(0,0)]; ax.plot(*zip(*pts),'k-',label='no fading, SNRs 10 and 4')
a2,b2,s2=C(g1*P1).mean(),C(g2*P2).mean(),C(g1*P1+g2*P2).mean(); pts2=[(0,0),(a2,0),(a2,s2-a2),(s2-b2,b2),(0,b2),(0,0)]
ax.plot(*zip(*pts2),'r--',label='Rayleigh fading, receiver knows $h_1,h_2$')
ax.set_xlabel('$R_1$ (bit/use)'); ax.set_ylabel('$R_2$ (bit/use)'); ax.legend(fontsize=7); fs.save(fig,'ch16_fading',params=dict(M=M,seed=1))
print('fading',a2,b2,s2,'nofade',a,b,s)
# ---- feedback
fig,ax=plt.subplots(figsize=(4.6,3.8)); P=10.
a,b,s=C(P),C(P),C(2*P); pts=[(0,0),(a,0),(a,s-a),(s-b,b),(0,b),(0,0)]; ax.plot(*zip(*pts),'k-',label='no feedback')
rho=np.linspace(0,1,2001); bx=[];
R1m=C(P*(1-rho**2)); Sm=C(2*P*(1+rho))
# union boundary
x=np.linspace(0,1,400)*C(P); best=np.zeros_like(x)
for r,rm,sm in zip(rho,R1m,Sm):
    best=np.maximum(best,np.where(x<=rm,np.minimum(rm,sm-x),0))
ax.plot(x,best,'r--',label='with feedback (Ozarow)'); 
sym=np.max(np.minimum(R1m,Sm/2)); print('symmetric fb',sym,'nofb',s/2, 'rho*',rho[np.argmax(np.minimum(R1m,Sm/2))])
ax.plot(sym,sym,'rs'); ax.plot(s/2,s/2,'ks')
ax.set_xlabel('$R_1$ (bit/use)'); ax.set_ylabel('$R_2$ (bit/use)'); ax.legend(fontsize=7); fs.save(fig,'ch16_feedback',params=dict(P=P))
# ---- Gaussian BC and time sharing
Pt,N1,N2=10.,1.,4.
al=np.linspace(0,1,400); R1=C(al*Pt/N1); R2=C((1-al)*Pt/(al*Pt+N2))
fig,ax=plt.subplots(figsize=(5.0,3.8))
ax.fill(np.r_[R1,0],np.r_[R2,0],color='0.92'); ax.plot(R1,R2,'k-',label='capacity region (superposition)')
c1,c2=C(Pt/N1),C(Pt/N2); ax.plot([0,c1],[c2,0],'r--',label='time sharing')
xs_=np.linspace(0,c1,300); fd=np.zeros_like(xs_)
for lam_ in np.linspace(0.005,0.995,200):
    for P1_ in np.linspace(0.0005,0.9995,400)*Pt:
        a_=lam_*C(P1_/lam_/N1); b_=(1-lam_)*C((Pt-P1_)/(1-lam_)/N2)
        fd=np.maximum(fd,np.where(xs_<=a_,b_,0))
ax.plot(xs_,fd,'b:',lw=2,label='FDMA (best bandwidth and power split)'); print('FDMA R2 at R1=.792',np.interp(.792,xs_,fd),'at .865',np.interp(.865,xs_,fd))
for a_ in [.2,.5,.8]:
    ax.plot(C(a_*Pt/N1),C((1-a_)*Pt/(a_*Pt+N2)),'ko',ms=4); ax.annotate(f'$\\alpha={a_}$',(C(a_*Pt/N1),C((1-a_)*Pt/(a_*Pt+N2))),(C(a_*Pt/N1)+.05,C((1-a_)*Pt/(a_*Pt+N2))+.05),fontsize=7)
ax.set_xlabel('$R_1$ (bit/use), strong user'); ax.set_ylabel('$R_2$ (bit/use), weak user'); ax.legend(fontsize=7,loc='upper right'); fs.save(fig,'ch16_gbc',params=dict(P=Pt,N1=N1,N2=N2))
# ---- BSC BC
p1,p2=.05,.2; cs=lambda a,p:a*(1-p)+(1-a)*p
a=np.linspace(0,.5,300); r1=h(cs(a,p1))-h(p1); r2=1-h(cs(a,p2))
fig,ax=plt.subplots(figsize=(4.6,3.6)); ax.plot(r1,r2,'k-',label='superposition region'); ax.plot([0,1-h(p1)],[1-h(p2),0],'r--',label='time sharing')
ax.plot(r1[[0,-1]],r2[[0,-1]],'ko',ms=4); ax.set_xlabel('$R_1$ (bit/use), BSC(0.05) user'); ax.set_ylabel('$R_2$ (bit/use), BSC(0.2) user'); ax.legend(fontsize=7); fs.save(fig,'ch16_bsc_bc',params=dict(p1=p1,p2=p2))
# ---- duality
g1,g2=1.,.25; P=10.
R1=C(al*P*g1); R2=C((1-al)*P*g2/(al*P*g2+1))
xs=np.linspace(0,C(g1*P),500); best=np.zeros_like(xs)
for q in np.linspace(0,1,2001):
    Pa,Pb=q*P,(1-q)*P; A,B,S=C(g1*Pa),C(g2*Pb),C(g1*Pa+g2*Pb)
    best=np.maximum(best,np.where(xs<=A,np.minimum(B,S-xs),0))
bcR2=np.interp(xs,R1[::-1] if R1[0]>R1[-1] else R1, R2[::-1] if R1[0]>R1[-1] else R2) if False else None
# BC boundary for comparison: invert R1(alpha)
a_of=(2**(2*xs)-1)/(P*g1); bc=C((1-a_of)*P*g2/(a_of*P*g2+1))
print('duality max gap',np.max(np.abs(best-bc)))
fig,ax=plt.subplots(figsize=(4.8,3.8)); ax.plot(xs,bc,'k-',label='BC region boundary (superposition)')
ax.plot(xs[::25],best[::25],'ro',ms=4,label='dual MAC, union over $P_1'+"'"+'+P_2'+"'"+'=P$')
for q,ls,c in [(.25,'--','b'),(.5,'-.','c'),(.75,':','m')]:
    Pa,Pb=q*P,(1-q)*P; A,B,S=C(g1*Pa),C(g2*Pb),C(g1*Pa+g2*Pb); pts=[(0,B),(S-B,B),(A,S-A),(A,0)]; ax.plot(*zip(*pts),color=c,ls=ls,lw=1,label=f'one dual MAC pentagon, $P_1\'={q}P$')
ax.set_xlabel('$R_1$ (bit/use)'); ax.set_ylabel('$R_2$ (bit/use)'); ax.set_ylim(0,1.25); ax.legend(fontsize=6.5,loc='upper right'); fs.save(fig,'ch16_duality',params=dict(g1=g1,g2=g2,P=P))
