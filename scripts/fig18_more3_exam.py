"""Round-3 figures for chapter 18: asymmetric strong IC, two-way relay rates, funnelling chain, relay degrees of freedom, Z channel."""
import numpy as np, figstyle as fs
from figstyle import plt, LS
C=lambda x:0.5*np.log2(1+x)
def pent(a,b,s): return [(0,0),(a,0),(a,s-a),(s-b,b),(0,b),(0,0)]
# A: asymmetric strong IC
P=10.;a_,b_=4.,15.
c1=C(P);c2=C(P);s=min(C(P+a_*P),C(b_*P+P))
print('A: C(P)',c1,'C(P+aP)',C(P+a_*P),'C(bP+P)',C(b_*P+P),'sum',s,'sym',s/2)
print(' TIN',C(P/(1+a_*P)),C(P/(1+b_*P)),'TDMA sym',c1/2)
print(' rx1 decode X2 at R2=C(P):',C(a_*P/(1+P)),'vs',C(P),' rx2 decode X1:',C(b_*P/(1+P)))
fig,ax=plt.subplots(figsize=(4.8,3.8)); pts=pent(c1,c2,s); ax.fill(*zip(*pts),color='0.92'); ax.plot(*zip(*pts),'k-')
ax.plot([0,c1],[c2,0],'r--',lw=1); ax.plot(s/2,s/2,'ko'); ax.plot(C(P/(1+a_*P)),C(P/(1+b_*P)),'bs'); ax.plot(c1/2,c2/2,'r^')
ax.set_xlim(0,2); ax.set_ylim(0,2); ax.set_xlabel('$R_1$ (bit per use)'); ax.set_ylabel('$R_2$ (bit per use)')
fs.save(fig,'ch18_more3_icexam',params=dict(P=P,a=a_,b=b_))
# B: two-way relay
SA,SB=100.,10.; CA,CB=C(SA),C(SB); Cs=C(SA+SB); Cm=min(CA,CB)
Rr=1/(2/CA+2/CB); Rx=1/(1/CA+1/CB+1/Cm); t1=max(1/CA,1/CB,2/Cs); Rm=1/(t1+1/Cm)
print('B: CA,CB,Csum',CA,CB,Cs,'routing',Rr,'XOR',Rx,'MABC',Rm,'t1 frac',t1*Rm,'t2',Rm/Cm)
print(' upper (B link limit)',Cm, 'bound: slots times',1/(1/CB+1/CB))
fig,ax=plt.subplots(figsize=(4.4,3.2)); ax.bar([0,1,2],[Rr,Rx,Rm],color=['0.7','0.5','0.3'],edgecolor='k'); ax.set_xticks([0,1,2]); ax.set_xticklabels(['routing\n(4 phases)','XOR\n(3 phases)','MAC phase\n(2 phases)'])
for i,v in enumerate([Rr,Rx,Rm]): ax.text(i,v+0.02,'%.3f'%v,ha='center',fontsize=9)
ax.set_ylabel('rate per direction $R$ (bit per use)'); ax.set_ylim(0,1.05)
fs.save(fig,'ch18_more3_twoway',params=dict(SA=SA,SB=SB))
# C: funnelling
W=1.0;snr=10**1.5;Chop=W*np.log2(1+snr); r=0.02;N=40
print('C: hop cap',Chop,'reuse3',Chop/3,'Nmax reuse3',Chop/3/r,'load last',N*r)
Nn=np.arange(1,200); print(' shared-channel Nmax',max(n for n in Nn if n*(n+1)/2*r<=Chop))
j=np.arange(1,N+1)
fig,ax=plt.subplots(figsize=(4.8,3.4)); ax.bar(j,j*r,color='0.7',edgecolor='k',lw=.4)
ax.axhline(Chop/3,color='r',ls='--',label='hop capacity / 3 (spatial reuse)'); ax.axhline(Chop,color='b',ls='-.',label='hop capacity')
ax.set_xlabel('hop index $j$ counted from the far end'); ax.set_ylabel('load on hop $j$ (Mbit/s)'); ax.legend(frameon=False,fontsize=8,loc='center left'); ax.set_ylim(0,5.8)
fs.save(fig,'ch18_more3_funnel',params=dict(N=N,r=r))
# D: relay DoF
def DF(Ssd,Ssr,Srd):
    rho=np.linspace(0,1,2001)
    return np.max(np.minimum(C((1-rho**2)*Ssr),C(Ssd+Srd+2*rho*np.sqrt(Ssd*Srd))))
def CS(Ssd,Ssr,Srd):
    rho=np.linspace(0,1,2001)
    return np.max(np.minimum(C((Ssd+Ssr)*(1-rho**2)),C(Ssd+Srd+2*rho*np.sqrt(Ssd*Srd))))
Sdb=np.arange(0,61,2); S=10**(Sdb/10)
dr=C(S); df=np.array([DF(x,10*x,2*x) for x in S]); cs=np.array([CS(x,10*x,2*x) for x in S])
for d in [0,10,20,30,40,60]:
    i=d//2; print(' S dB',d,'direct',dr[i],'DF',df[i],'cutset',cs[i],'gain',df[i]-dr[i],'ratio',df[i]/dr[i])
fig,axs=plt.subplots(1,2,figsize=(7.4,3.3)); axs[0].plot(Sdb,dr,'k-',label='direct link'); axs[0].plot(Sdb,df,'r--',label='decode-and-forward'); axs[0].plot(Sdb,cs,'b-.',label='cut-set bound')
axs[0].set_xlabel('$S_{SD}$ (dB)'); axs[0].set_ylabel('rate (bit per use)'); axs[0].legend(frameon=False,fontsize=8)
axs[1].plot(Sdb,df-dr,'r--'); axs[1].plot(Sdb,cs-dr,'b-.'); axs[1].set_xlabel('$S_{SD}$ (dB)'); axs[1].set_ylabel('gain over direct (bit)'); axs[1].set_ylim(0,2.6)
fs.save(fig,'ch18_more3_relaydof',params={})
# E: Z channel
b=3.;P1=P2=10.
sz=C(b*P1+P2); print('E: C(P)',C(P1),'sum',sz,'corner1',C(b*P1/(1+P2)),C(P2),'sum check',C(b*P1/(1+P2))+C(P2),'corner2',C(P1),sz-C(P1))
print(' TIN',C(P1),C(P2/(1+b*P1)),'sum',C(P1)+C(P2/(1+b*P1)),'TDMA',C(P1)/2)
print(' very strong needs b>=',1+P2)
fig,ax=plt.subplots(figsize=(4.8,3.8)); pts=pent(C(P1),C(P2),sz); ax.fill(*zip(*pts),color='0.92'); ax.plot(*zip(*pts),'k-')
ax.plot([0,C(P1)],[C(P2),0],'r--',lw=1); ax.plot(C(P1),C(P2/(1+b*P1)),'bs'); ax.plot(C(b*P1/(1+P2)),C(P2),'ko'); ax.plot(C(P1),sz-C(P1),'ko'); ax.plot(sz/2,sz/2,'g^')
ax.set_xlim(0,2); ax.set_ylim(0,2); ax.set_xlabel('$R_1$ (bit per use)'); ax.set_ylabel('$R_2$ (bit per use)')
fs.save(fig,'ch18_more3_zchan',params=dict(b=b,P=P1))
