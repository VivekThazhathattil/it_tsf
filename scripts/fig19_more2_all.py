"""Round-2 figures for chapter 19: BSC wiretap, equal power optimality, spatial correlation, low-SNR Eb/N0, artificial noise."""
import numpy as np, figstyle as fs
from figstyle import plt
from scipy.linalg import sqrtm
rng=np.random.default_rng(7)
h=lambda p:-p*np.log2(p)-(1-p)*np.log2(1-p)
# A: BSC wiretap
pb=0.05; pe=np.linspace(0.05,0.5,200)
fig,ax=plt.subplots(figsize=(4.8,3.4))
ax.plot(pe,1-h(pb)+0*pe,'b-.',label='$I(X;Y)$, Bob'); ax.plot(pe,1-h(pe),'r--',label='$I(X;Z)$, Eve'); ax.plot(pe,h(pe)-h(pb),'k-',label='secrecy capacity')
ax.set_xlabel("Eve's crossover probability $p_E$"); ax.set_ylabel('bit per channel use'); ax.legend(fontsize=7)
fs.save(fig,'ch19_more2_bscwt',params=dict(pb=pb))
print('Cs',h(0.2)-h(pb),1-h(pb),1-h(0.2),h(0.5)-h(pb))
# B: equal power optimality, 2x2 Rayleigh, snr=10
N=200000; snr=10.
G=(rng.standard_normal((N,2,2))+1j*rng.standard_normal((N,2,2)))/np.sqrt(2)
a=np.linspace(0,2,41); cap=[]
for ai in a:
    Q=np.diag([ai,2-ai])*snr/2; M=np.eye(2)+G@Q@np.conj(np.swapaxes(G,1,2)); cap.append(np.log2(np.linalg.det(M).real).mean())
cap=np.array(cap); print('equal',cap[20],'one antenna',cap[-1],cap[0],cap.max())
fig,ax=plt.subplots(figsize=(4.8,3.4)); ax.plot(a,cap,'k-'); ax.plot(1,cap[20],'ro'); ax.set_xlabel('power on antenna 1, $a$  (antenna 2 gets $2-a$)'); ax.set_ylabel('ergodic rate (bit per use)')
fs.save(fig,'ch19_more2_equalpower',params=dict(N=N,snr=snr))
# C: spatial correlation, 4x4, snr=10
n=4; snr=10.; rhos=np.linspace(0,0.99,12); capc=[]
def expcorr(rho): return rho**np.abs(np.subtract.outer(np.arange(n),np.arange(n)))
N=40000
for rho in rhos:
    Rh=np.real(sqrtm(expcorr(rho))); G=(rng.standard_normal((N,n,n))+1j*rng.standard_normal((N,n,n)))/np.sqrt(2)
    H=Rh@G@Rh; capc.append(np.log2(np.linalg.det(np.eye(n)+snr/n*H@np.conj(np.swapaxes(H,1,2))).real).mean())
gr=(rng.standard_normal((N,n,1))+1j*rng.standard_normal((N,n,1)))/np.sqrt(2); gt=(rng.standard_normal((N,1,n))+1j*rng.standard_normal((N,1,n)))/np.sqrt(2)
Hk=gr@gt; key=np.log2(np.linalg.det(np.eye(n)+snr/n*Hk@np.conj(np.swapaxes(Hk,1,2))+0j).real).mean()
# keyhole with unit-variance product normalised so E|h_ij|^2=1
print('corr caps',np.round(capc,2),'keyhole',key,'1x1',np.mean(np.log2(1+snr*rng.exponential(size=N))),'4x1 SIMO',np.mean(np.log2(1+snr*rng.gamma(4,size=N))))
fig,ax=plt.subplots(figsize=(4.8,3.4)); ax.plot(rhos,capc,'k-o',ms=3,label='exponential correlation at both ends'); ax.axhline(key,color='r',ls='--',label='keyhole (rank 1)'); ax.set_xlabel('neighbour correlation $r$'); ax.set_ylabel('ergodic rate (bit per use)'); ax.legend(fontsize=7)
fs.save(fig,'ch19_more2_corr',params=dict(n=n,snr=snr,N=N))
# D: low-SNR
sn=np.logspace(-3.5,2.5,60); fig,ax=plt.subplots(figsize=(5,3.5)); N=20000
def mimo(nt,nr,s):
    G=(rng.standard_normal((N,nr,nt))+1j*rng.standard_normal((N,nr,nt)))/np.sqrt(2); return np.log2(np.linalg.det(np.eye(nr)+s/nt*G@np.conj(np.swapaxes(G,1,2))).real).mean()
for (nt,nr),c,ls in [((1,1),'k','-'),((1,4),'r','--'),((4,4),'b','-.')]:
    C=np.array([mimo(nt,nr,s) for s in sn]); eb=10*np.log10(sn/C); ax.plot(eb,C,color=c,ls=ls,label='$%d\\times%d$'%(nt,nr)); print(nt,nr,'low snr Eb/N0',eb[0],10*np.log10(np.log(2)/nr))
ax.set_xscale('linear'); ax.set_yscale('log'); ax.set_xlim(-10,20); ax.set_ylim(1e-3,30)
ax.set_xlabel('$E_b/N_0$ (dB)'); ax.set_ylabel('spectral efficiency (bit per use)'); ax.legend(fontsize=8)
fs.save(fig,'ch19_more2_ebn0',params=dict(N=N))
# E: artificial noise
def an(nt,P,phi,N=100000,seed=11):
    r=np.random.default_rng(seed); hb=(r.standard_normal((N,nt))+1j*r.standard_normal((N,nt)))/np.sqrt(2); he=(r.standard_normal((N,nt))+1j*r.standard_normal((N,nt)))/np.sqrt(2)
    nb=np.linalg.norm(hb,axis=1); w=np.conj(hb)/nb[:,None]    # beam to Bob
    sb=phi*P*nb**2
    sig=np.abs((he*w).sum(1))**2*phi*P
    # AN power at Eve: project he onto null space of hb^T (orthogonal complement of conj(hb)); AN spread over nt-1 dims
    proj=he-((he*w).sum(1)[:,None])*np.conj(w)*0   # (he . w) component along w ; w is unit vector in C^nt, he.w=sum he_i w_i
    comp=(he*w).sum(1); # he^T w
    tot=(np.abs(he)**2).sum(1)  # ||he||^2 = |he.w'|^2 + rest  with w' = conj(w)?? 
    # null space of hb^T: vectors z with hb^T z=0; signal direction w=conj(hb)/|hb| has hb^T w=|hb|. Basis of the complement is orthogonal to w in the Hermitian sense: <z,w>=sum conj(w_i) z_i = hb^T z/|hb|=0.
    comp_sig=np.abs((he*w).sum(1))**2   # |he^T w|^2 = projection of conj-he... computed below properly
    # energy of he^T on the subspace orthogonal to w: ||he||^2 - |he^T w|^2
    anp=(tot-comp_sig)*(1-phi)*P/(nt-1)
    sinr=sig/(1+anp); rs=np.maximum(np.log2(1+sb)-np.log2(1+sinr),0); return rs.mean()
phis=np.linspace(0.02,1,50); fig,ax=plt.subplots(figsize=(4.8,3.4))
for nt,c,ls in [(2,'k','-'),(4,'r','--'),(8,'b','-.')]:
    v=[an(nt,10.,p) for p in phis]; ax.plot(phis,v,color=c,ls=ls,label='$n_t=%d$'%nt); print(nt,'phi*',phis[int(np.argmax(v))],max(v),'no AN',v[-1])
ax.set_xlabel('fraction of power on the data signal $\\varphi$'); ax.set_ylabel('average secrecy rate (bit per use)'); ax.legend(fontsize=8)
fs.save(fig,'ch19_more2_an',params=dict(P=10,N=100000))
