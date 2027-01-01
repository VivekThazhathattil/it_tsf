"""Round-3 figures for chapter 19: eigenmode water-filling exam, 2x2 strategies, uplink to a fusion centre, LOS MIMO, MISO secrecy."""
import numpy as np, scipy.linalg as sl, figstyle as fs
from figstyle import plt, LS
rng=np.random.default_rng(3)
def wf(lam,P):
    idx=np.argsort(-lam); l=lam[idx]
    for m in range(len(l),0,-1):
        mu=(P+np.sum(1/l[:m]))/m
        if mu>1/l[m-1]: break
    p=np.maximum(mu-1/lam,0); return p,mu
# A: 3x3 exam
H=np.array([[2.,.5,0.],[.5,1.,.5],[0.,.5,.4]]); P=6.
sv=np.linalg.svd(H,compute_uv=False); lam=sv**2
print('A: sv',sv,'lam',lam,'sum lam',lam.sum(),'fro2',(H**2).sum())
p,mu=wf(lam,P); print(' mu',mu,'p',p,'sum',p.sum(),'rates',np.log2(1+p*lam),'C_wf',np.log2(1+p*lam).sum())
pe=np.full(3,P/3); print(' equal rates',np.log2(1+pe*lam),'C_eq',np.log2(1+pe*lam).sum(),'det check',np.log2(np.linalg.det(np.eye(3)+P/3*H@H.T)))
print(' best mode only',np.log2(1+P*lam[0]),' two modes equal power',np.log2(1+P/2*lam[0])+np.log2(1+P/2*lam[1]))
fig,ax=plt.subplots(figsize=(4.8,3.4)); inv=1/lam
for i in range(3): ax.bar(i,inv[i],color='0.8',edgecolor='k'); ax.bar(i,p[i],bottom=inv[i],color='0.5' if p[i]>0 else 'w',edgecolor='k')
ax.axhline(mu,color='r',ls='--'); ax.set_xticks(range(3)); ax.set_xticklabels(['mode 1','mode 2','mode 3']); ax.set_ylabel('$1/\\lambda_i$ and water level'); ax.set_ylim(0,8); ax.text(2,7.2,'$1/\\lambda_3=147$\n(off scale)',ha='center',fontsize=8)
ax.text(2.3,mu+0.1,'$\\mu$',color='r'); ax.set_xlim(-.6,2.7)
fs.save(fig,'ch19_more3_wf3',params=dict(P=P))
# B: 2x2 strategies
H2=np.array([[1.2,.6],[.3,.9]]); s2=np.linalg.svd(H2,compute_uv=False); print('B: sv',s2,'fro2',(H2**2).sum(),'lam',s2**2)
def rates(rho):
    eq=np.log2(np.linalg.det(np.eye(2)+rho/2*H2@H2.T)); p,mu=wf(s2**2,rho); w=np.log2(1+p*s2**2).sum()
    bf=np.log2(1+rho*s2[0]**2); al=np.log2(1+rho*(H2**2).sum()/2); si=np.log2(1+rho*max((H2[:,0]**2).sum(),(H2[:,1]**2).sum()))
    return eq,w,bf,al,si
for d in [0,10,20,30]:
    r=10**(d/10); print(' rho dB',d,['%.3f'%x for x in rates(r)])
db=np.linspace(0,30,61); R=np.array([rates(10**(d/10)) for d in db])
fig,ax=plt.subplots(figsize=(4.8,3.6))
for j,(lab,c,ls) in enumerate([('equal power (no CSIT)','k','-'),('water-filling (CSIT)','r','--'),('beamforming, 1 stream','b','-.'),('Alamouti','m',':')]):
    jj=[0,1,2,3][j]; ax.plot(db,R[:,jj],color=c,ls=ls,label=lab)
ax.set_xlabel('total SNR $\\rho$ (dB)'); ax.set_ylabel('rate (bit per use)'); ax.legend(frameon=False,fontsize=8)
fs.save(fig,'ch19_more3_strategies',params=dict(H=H2.tolist()))
# C: uplink to fusion centre
K=16; rho=1.; Ms=[1,4,16,32,64,128,256]; nd=300
print('C:')
rowsC=[]
for M in Ms:
    opt=zf=mf=0
    for _ in range(nd):
        Hc=(rng.standard_normal((M,K))+1j*rng.standard_normal((M,K)))/np.sqrt(2)
        G=Hc.conj().T@Hc
        opt+=np.log2(np.linalg.det(np.eye(K)+rho*G).real)
        if M>=K: zf+=np.sum(np.log2(1+rho/np.real(np.diag(np.linalg.inv(G)))))
        d=np.real(np.diag(G)); off=(np.abs(G)**2).sum(1)-d**2
        mf+=np.sum(np.log2(1+rho*d**2/(1+rho*off)))
    opt/=nd;zf/=nd if M>=K else 1;mf/=nd; rowsC.append((M,opt,zf if M>=K else np.nan,mf))
    print(' M',M,'MMSE-SIC sum',opt,'ZF',zf,'MF',mf,'per probe opt',opt/K,'bound K log2(1+M rho)',K*np.log2(1+M*rho))
rowsC=np.array(rowsC)
fig,ax=plt.subplots(figsize=(4.8,3.6)); ax.semilogx(rowsC[:,0],rowsC[:,1],'k-o',ms=4,label='optimal (joint decoding)'); ax.semilogx(rowsC[:,0],rowsC[:,2],'r--s',ms=4,label='zero forcing'); ax.semilogx(rowsC[:,0],rowsC[:,3],'b-.^',ms=4,label='matched filter')
ax.semilogx(rowsC[:,0],K*np.log2(1+rowsC[:,0]*rho),'g:',label='interference-free bound'); ax.set_xlabel('fusion-centre antennas $M$'); ax.set_ylabel('sum rate (bit per use)'); ax.legend(frameon=False,fontsize=8)
fs.save(fig,'ch19_more3_uplink',params=dict(K=K,rho=rho))
# D: LOS 2x2
lam_=0.1;Rr=100.;k=2*np.pi/lam_
def los(dt,dr):
    xt=np.array([-dt/2,dt/2]); xr=np.array([-dr/2,dr/2]); r=np.sqrt(Rr**2+(xr[:,None]-xt[None,:])**2); return np.exp(-1j*k*r)
x=np.linspace(0.01,2.0,400); rho=100.; cap=[];sg=[]
for u in x:
    d=np.sqrt(u*lam_*Rr); s=np.linalg.svd(los(d,d),compute_uv=False); sg.append(s); cap.append(np.sum(np.log2(1+rho/2*s**2)))
sg=np.array(sg); i0=np.argmin(abs(x-0.5)); print('D: at u=0.5',sg[i0],'cap',cap[i0],'u=0.01',sg[0],cap[0],'dt=dr',np.sqrt(0.5*lam_*Rr),'max cap',max(cap),'2log2(1+rho)',2*np.log2(1+rho),'rank1',np.log2(1+rho*4))
fig,axs=plt.subplots(1,2,figsize=(7.4,3.3)); axs[0].plot(x,sg[:,0]**2,'k-',label='$\\sigma_1^2$'); axs[0].plot(x,sg[:,1]**2,'r--',label='$\\sigma_2^2$'); axs[0].set_xlabel('$d_td_r/(\\lambda R)$'); axs[0].set_ylabel('squared singular value'); axs[0].set_ylim(0,5.2); axs[0].legend(frameon=False,fontsize=8,loc='upper center',ncol=2)
axs[1].plot(x,cap,'b-.'); axs[1].set_xlabel('$d_td_r/(\\lambda R)$'); axs[1].set_ylabel('capacity (bit per use)'); axs[1].axvline(0.5,color='g',ls=':')
fs.save(fig,'ch19_more3_los',params=dict(lam=lam_,R=Rr,rho=rho))
# E: MISO wiretap
hb=np.array([1.,.5]); he=np.array([.6,.9]); rho=10.
A=np.eye(2)+rho*np.outer(hb,hb); B=np.eye(2)+rho*np.outer(he,he); ev,V=sl.eigh(A,B); w=V[:,-1]/np.linalg.norm(V[:,-1])
print('E: lam max',ev[-1],'Cs',np.log2(ev[-1]),'w',w,'Bob rate',np.log2(1+rho*(hb@w)**2),'Eve rate',np.log2(1+rho*(he@w)**2))
th=np.linspace(0,np.pi,721); ww=np.stack([np.cos(th),np.sin(th)]); cs=np.log2((1+rho*(hb@ww)**2)/(1+rho*(he@ww)**2)); print(' brute',cs.max(),th[cs.argmax()],np.arctan2(w[1],w[0]))
wm=hb/np.linalg.norm(hb); print(' matched to Bob',np.log2(1+rho*(hb@wm)**2),np.log2(1+rho*(he@wm)**2),'Cs',np.log2((1+rho*(hb@wm)**2)/(1+rho*(he@wm)**2)))
wz=np.array([he[1],-he[0]]); wz/=np.linalg.norm(wz); print(' null Eve',np.log2(1+rho*(hb@wz)**2),'Cs',np.log2(1+rho*(hb@wz)**2))
fig,ax=plt.subplots(figsize=(4.8,3.4)); ax.plot(np.degrees(th),np.log2(1+rho*(hb@ww)**2),'b-.',label='Bob'); ax.plot(np.degrees(th),np.log2(1+rho*(he@ww)**2),'r--',label='Eve'); ax.plot(np.degrees(th),cs,'k-',label='secrecy rate')
ax.axhline(0,color='0.5',lw=.6); ax.plot(np.degrees(th[cs.argmax()]),cs.max(),'ko'); ax.set_xlabel('beam angle $\\theta$ (degrees)'); ax.set_ylabel('rate (bit per use)'); ax.legend(frameon=False,fontsize=8)
fs.save(fig,'ch19_more3_miso',params=dict(rho=rho))
