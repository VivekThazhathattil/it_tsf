import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.stats import norm, binom
from scipy.optimize import brentq, linprog
Q=norm.sf
h2=lambda p: -p*np.log2(p)-(1-p)*np.log2(1-p)
# ---- A polar on BEC
def polar_eps(eps,n):
    z=np.array([eps])
    for _ in range(n): z=np.concatenate([2*z-z*z,z*z]) if False else np.stack([2*z-z*z,z*z],1).ravel()
    return z
e0=0.4;R=0.5
fig,ax=plt.subplots(figsize=(5.2,3.4))
eps=np.linspace(0.1,0.5,80);out={}
for (n,c,l) in [(8,'k','-'),(10,'r','--')]:
    N=2**n;K=N//2
    zd=polar_eps(e0,n);idx=np.argsort(zd)[:K]   # info set chosen at design eps e0
    pb=[]
    for e in eps: pb.append(min(1,polar_eps(e,n)[idx].sum()))
    ax.semilogy(eps,pb,c+l,label=f'polar SC bound, $N={N}$')
    ideal=[binom.sf(N-K,N,e) for e in eps]
    ax.semilogy(eps,ideal,c+':',label=f'ideal MDS-like, $N={N}$')
    out[N]=(np.interp(1e-3,pb[::-1],eps[::-1]) if False else None)
    na=[Q(np.sqrt(N)*(1-e-R)/np.sqrt(e*(1-e))) for e in eps]
    if N==1024: ax.semilogy(eps,na,'b-.',label='normal approx., $N=1024$')
    pbn=np.array(pb);print(N,'eps at Pb=1e-3: polar',np.interp(np.log(1e-3),np.log(pbn+1e-300),eps),'ideal',np.interp(np.log(1e-3),np.log(np.array(ideal)+1e-300),eps))
ax.axvline(0.5,color='g',ls=(0,(5,1,1,1,1,1)),label='capacity limit $\\epsilon=0.5$')
ax.set_ylim(1e-8,1.5);ax.set_xlabel('erasure probability $\\epsilon$');ax.set_ylabel('block error probability');ax.legend(fontsize=7,loc='upper left')
fig.tight_layout()
fs.save(fig,'ch21_more_polar_finite',params=dict(design_eps=e0,rate=R))
# ---- B soft vs hard capacity
gh_x,gh_w=np.polynomial.hermite_e.hermegauss(200);gh_w=gh_w/gh_w.sum()
def C_soft(s): # sigma noise std, BPSK +-1
    z=gh_x;y=1+s*z;# input +1 sent; LLR=2y/s^2
    return 1-np.sum(gh_w*np.log2(1+np.exp(-2*y/s**2)))
def ebn0(s,Rr): return 1/(2*s*s*Rr)
Rs=np.linspace(0.05,0.95,60);es=[];eh=[];eg=[]
for r in Rs:
    s=brentq(lambda s:C_soft(s)-r,0.2,8);es.append(10*np.log10(ebn0(s,r)))
    s=brentq(lambda s:1-h2(Q(1/s))-r,0.2,8);eh.append(10*np.log10(ebn0(s,r)))
    eg.append(10*np.log10((2**(2*r)-1)/(2*r)))
fig,ax=plt.subplots(figsize=(5.2,3.4))
ax.plot(es,Rs,'k-',label='binary input, soft decisions');ax.plot(eh,Rs,'r--',label='binary input, hard decisions (BSC)');ax.plot(eg,Rs,'b-.',label='Gaussian input (unconstrained)')
ax.set_xlabel('$E_b/N_0$ (dB)');ax.set_ylabel('code rate $R$ (bit per channel use)');ax.legend(fontsize=8,loc='lower right');ax.set_xlim(-2,12)
fig.tight_layout()
fs.save(fig,'ch21_more_soft_hard')
for r in [0.5,0.25,0.75]:
    s=brentq(lambda s:C_soft(s)-r,0.2,8);s2=brentq(lambda s:1-h2(Q(1/s))-r,0.2,8)
    print('R',r,'soft',10*np.log10(ebn0(s,r)),'hard',10*np.log10(ebn0(s2,r)),'gauss',10*np.log10((2**(2*r)-1)/(2*r)))
# ---- C Golay
g=[1,0,1,0,1,1,1,0,0,0,1,1]  # 1+x^2+x^4+x^5+x^6+x^10+x^11 low->high (12 coefficients up to x^11)
g=np.array(g,dtype=np.uint8);G=np.zeros((12,23),dtype=np.uint8)
for i in range(12): G[i,i:i+12]=g
msgs=((np.arange(4096)[:,None]>>np.arange(12))&1).astype(np.uint8)
cw=(msgs@G)%2;cw=np.hstack([cw,cw.sum(1,keepdims=True)%2])
wt=cw.sum(1).astype(int);A=np.bincount(wt,minlength=25);print('Golay24 weights',{w:int(a) for w,a in enumerate(A) if a})
n,k=24,12;Rg=0.5;eb=np.linspace(0,10,101);ebl=10**(eb/10)
Pw_soft=np.zeros_like(ebl)
for w in range(1,25):
    if A[w]: Pw_soft+=A[w]*Q(np.sqrt(2*w*Rg*ebl))
dlt=Q(np.sqrt(2*Rg*ebl));Pw_hard=binom.sf(3,24,dlt)
dl1=Q(np.sqrt(2*ebl));Pw_unc=1-(1-dl1)**12
fig,ax=plt.subplots(figsize=(5.2,3.4))
ax.semilogy(eb,Pw_unc,'k-',label='uncoded, 12 bits');ax.semilogy(eb,Pw_hard,'r--',label='Golay, hard decisions, $t=3$');ax.semilogy(eb,np.minimum(Pw_soft,1),'b-.',label='Golay, soft ML, union bound')
ax.set_ylim(1e-9,1.5);ax.set_xlabel('$E_b/N_0$ (dB)');ax.set_ylabel('block error probability');ax.legend(fontsize=8,loc='lower left')
fig.tight_layout()
fs.save(fig,'ch21_more_golay',params=dict(n=24,k=12))
for t in [4,6,8]:
    i=np.argmin(abs(eb-t));print('Eb/N0',t,'unc',Pw_unc[i],'hard',Pw_hard[i],'soft',Pw_soft[i])
for target in [1e-4,1e-6]:
    f=lambda P: eb[np.argmax(P<target)]
    print('target',target,'unc',f(Pw_unc),'hard',f(Pw_hard),'soft',f(Pw_soft))
print('asymp gain',10*np.log10(0.5*8))
