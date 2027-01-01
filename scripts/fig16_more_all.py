"""Extra figures for chapter 16: SIC order, total-power region, erasure vs BSC broadcast, TIN, ALOHA, multiuser diversity."""
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.special import exp1, gammaincc
from scipy.integrate import quad
C=lambda x:0.5*np.log2(1+x)
h=lambda p:np.where((p>0)&(p<1),-p*np.log2(np.clip(p,1e-300,1))-(1-p)*np.log2(np.clip(1-p,1e-300,1)),0.)
# A: decoding order
P1,P2=10.,4.
cA=(C(P1/(1+P2)),C(P2)); cB=(C(P1),C(P2/(1+P1))); S=C(P1+P2)
print('A',cA,cB,S,cA[0]+cA[1],cB[0]+cB[1])
Rs=min(C(P1),C(P2),S/2); lam=(cB[0]-Rs)/(cB[0]-cA[0]); print('sym',Rs,lam)
fig,ax=plt.subplots(figsize=(4.6,3.8))
pts=[(0,0),(C(P1),0),cB,cA[::1],(0,C(P2))]
pts=[(0,0),(C(P1),0),(C(P1),S-C(P1)),(S-C(P2),C(P2)),(0,C(P2)),(0,0)]
ax.fill(*zip(*pts),color='0.92'); ax.plot(*zip(*pts),'k-')
ax.plot(*cB,'ro'); ax.annotate('user 1 decoded last\n$(%.2f,\\,%.2f)$'%cB,cB,(cB[0]-0.75,cB[1]+0.35),color='r',fontsize=8,arrowprops=dict(arrowstyle='-',color='r'))
ax.plot(*cA,'bs'); ax.annotate('user 2 decoded last\n$(%.2f,\\,%.2f)$'%cA,cA,(cA[0]-0.7,cA[1]-0.55),color='b',fontsize=8,arrowprops=dict(arrowstyle='-',color='b'))
ax.plot([0,S],[S,0],'k:',lw=.8)
ax.plot(Rs,Rs,'g^'); ax.annotate('equal rates',(Rs,Rs),(Rs+.35,Rs+.2),color='g',fontsize=8,arrowprops=dict(arrowstyle='-',color='g'))
ax.set_xlabel('$R_1$ (bit/use)'); ax.set_ylabel('$R_2$ (bit/use)'); ax.set_xlim(0,2.1); ax.set_ylim(0,1.5)
fs.save(fig,'ch16_more_order',params=dict(P1_over_N=P1,P2_over_N=P2))
# B: total power budget
P=14.; fig,ax=plt.subplots(figsize=(4.6,3.8)); SP=C(P)
for p1 in np.linspace(0,P,8):
    p2=P-p1; pe=[(0,0),(C(p1),0),(C(p1),SP-C(p1)),(SP-C(p2),C(p2)),(0,C(p2)),(0,0)]
    ax.plot(*zip(*pe),color='0.6',lw=.7,ls=LS[0])
a=[C(p/(1+P-p)) for p in np.linspace(0,P,200)]; b=[C(P-p) for p in np.linspace(0,P,200)]
ax.plot([0,SP],[SP,0],'k-',label='union of all splits: $R_1+R_2=C(14)$')
ax.plot(a,b,'r--',label='corner points (user 2 last)')
pe=[(0,0),(C(10),0),(C(10),SP-C(10)),(SP-C(4),C(4)),(0,C(4)),(0,0)]; ax.plot(*zip(*pe),'b-.',label='fixed split $P_1=10,P_2=4$')
ax.set_xlabel('$R_1$ (bit/use)'); ax.set_ylabel('$R_2$ (bit/use)'); ax.legend(fontsize=7,loc='upper right'); ax.set_xlim(0,2.1); ax.set_ylim(0,2.7)
fs.save(fig,'ch16_more_totalpower',params=dict(P_over_N=P)); print('B',SP,C(7/8),C(7))
# C: BEC vs BSC broadcast
be=np.linspace(0,.5,400); hb=h(be); fig,ax=plt.subplots(1,2,figsize=(6.6,3.2))
e1,e2=.2,.5; R1=(1-e1)*hb; R2=(1-e2)*(1-hb)
ax[0].plot(R1,R2,'k-',label='superposition region'); ax[0].plot([0,1-e1],[1-e2,0],'r--',label='time sharing')
ax[0].set_xlabel('$R_1$ (bit/use)'); ax[0].set_ylabel('$R_2$ (bit/use)'); ax[0].legend(fontsize=7,loc='upper right')
p1,p2=.01,.25; bs=lambda b,p:b*(1-p)+(1-b)*p
R1=h(bs(be,p1))-h(np.array(p1)); R2=1-h(bs(be,p2))
ax[1].plot(R1,R2,'k-',label='superposition region'); ax[1].plot([0,1-h(np.array(p1))],[1-h(np.array(p2)),0],'r--',label='time sharing')
ax[1].set_xlabel('$R_1$ (bit/use)'); ax[1].set_ylabel('$R_2$ (bit/use)'); ax[1].legend(fontsize=7,loc='upper right')
ax[0].text(.02,.03,'(a) erasure BC',fontsize=8); ax[1].text(.02,.03,'(b) BSC BC',fontsize=8)
fig.tight_layout(); fs.save(fig,'ch16_more_erasure',params=dict(e1=e1,e2=e2,p1=p1,p2=p2))
b0=0.11; print('C hb(.11)',h(np.array(b0)),'BEC',.8*h(np.array(b0)),.5*(1-h(np.array(b0))),'BSC',h(np.array(bs(b0,p1)))-h(np.array(p1)),1-h(np.array(bs(b0,p2))),'tdma pt',(1-h(np.array(p1)))*.5,(1-h(np.array(p2)))*.5)
# D: TIN
fig,ax=plt.subplots(1,2,figsize=(6.8,3.2))
tin=(C(P1/(1+P2)),C(P2/(1+P1))); print('D tin',tin)
pe=[(0,0),(C(P1),0),(C(P1),S-C(P1)),(S-C(P2),C(P2)),(0,C(P2)),(0,0)]; ax[0].fill(*zip(*pe),color='0.92'); ax[0].plot(*zip(*pe),'k-')
ax[0].plot(*tin,'rs',label='treat as noise'); ax[0].plot(*cA,'bo',label='SIC corner'); ax[0].legend(fontsize=7,loc='upper right')
ax[0].set_xlabel('$R_1$ (bit/use)'); ax[0].set_ylabel('$R_2$ (bit/use)'); ax[0].set_xlim(0,2.1); ax[0].set_ylim(0,1.6)
sdb=np.linspace(0,30,200); s=10**(sdb/10)
ax[1].plot(sdb,C(2*s)/2,'k-',label='capacity (symmetric)'); ax[1].plot(sdb,C(s/(1+s)),'r--',label='treat as noise'); ax[1].plot(sdb,C(s),'b-.',label='alone (no interference)')
ax[1].set_xlabel('SNR of each user (dB)'); ax[1].set_ylabel('rate per user (bit/use)'); ax[1].legend(fontsize=7,loc='upper left')
fig.tight_layout(); fs.save(fig,'ch16_more_tin',params=dict(P1=P1,P2=P2))
for sd in (10,20): s=10**(sd/10); print('D sym',sd,C(2*s)/2,C(s/(1+s)),C(s))
print('neartfar',C(100/2),C(1/101),C(1))
# E: ALOHA
rng=np.random.default_rng(1); G=np.linspace(0.02,5,120); n=50; slots=20000
sim=[np.mean(rng.binomial(n,g/n,slots)==1) for g in G]
fig,ax=plt.subplots(figsize=(5.0,3.3))
ax.plot(G,G*np.exp(-G),'k-',label='$m=1$ (collision = loss)')
for m,ls,c in [(2,LS[1],'r'),(3,LS[2],'b')]:
    Sm=np.array([g*gammaincc(m,g) for g in G])
    ax.plot(G,Sm,color=c,ls=ls,label='$m=%d$ packets decodable'%m); print('E m',m,Sm.max(),G[Sm.argmax()])
ax.plot(G[::4],sim[::4],'ko',ms=3,mfc='none',label='simulation, $n=50$ users')
ax.set_xlabel('offered load $G$ (packets per slot)'); ax.set_ylabel('throughput (packets per slot)'); ax.set_ylim(0,1.8); ax.legend(fontsize=7,loc='upper right')
fs.save(fig,'ch16_more_aloha',params=dict(n=n,slots=slots)); print('E',np.exp(-1),max(sim),(1-1/50)**49)
# F: multiuser diversity
rho=10.; Ks=np.arange(1,201)
def emax(K): return quad(lambda x:np.log2(1+rho*x)*K*np.exp(-x)*(1-np.exp(-x))**(K-1),0,60,limit=200)[0]
em=np.array([emax(K) for K in Ks]); rr=np.exp(1/rho)*exp1(1/rho)/np.log(2)
Kmc=[1,2,5,20,100]; mc=[np.mean(np.log2(1+rho*rng.exponential(size=(40000,K)).max(1))) for K in Kmc]
fig,ax=plt.subplots(figsize=(5.0,3.3))
ax.semilogx(Ks,em,'k-',label='best-user scheduling (exact)'); ax.semilogx(Ks,np.full_like(em,rr),'r--',label='round robin')
ax.semilogx(Ks,np.log2(1+rho*np.log(Ks)),'b-.',label='$\\log_2(1+\\rho\\ln K)$')
ax.semilogx(Kmc,mc,'ko',ms=3,mfc='none',label='Monte Carlo'); ax.set_xlabel('number of users $K$'); ax.set_ylabel('sum rate (bit/use)'); ax.legend(fontsize=7,loc='lower right')
fs.save(fig,'ch16_more_mud',params=dict(rho=rho)); print('F',rr,[(K,em[K-1]) for K in Kmc],mc,[np.log2(1+rho*np.log(K)) for K in Kmc])
