"""ch21 round-5: Hamming weight enumerator, QAM vs Shannon limit, Reed-Solomon word error."""
import numpy as np, itertools, figstyle as fs
from scipy import stats, special, optimize
plt = fs.plt
Qf = lambda x: 0.5*special.erfc(x/np.sqrt(2))
# (A) Hamming(7,4)
G = np.array([[1,0,0,0,1,1,0],[0,1,0,0,1,0,1],[0,0,1,0,0,1,1],[0,0,0,1,1,1,1]])
cw = np.array([(np.array(m)@G)%2 for m in itertools.product([0,1],repeat=4)]); w = cw.sum(1); A = np.bincount(w,minlength=8)
H = np.array([[1,1,0,1,1,0,0],[1,0,1,1,0,1,0],[0,1,1,1,0,0,1]]); assert not ((cw@H.T)%2).any()
dual = np.array([(np.array(m)@H)%2 for m in itertools.product([0,1],repeat=3)]); B = np.bincount(dual.sum(1),minlength=8)
# MacWilliams: B_j = 1/2^k sum_i A_i K_j(i), K_j(i)=sum_s (-1)^s C(i,s)C(n-i,j-s)
n=7; Bmw = [sum(A[i]*sum((-1)**s*special.comb(i,s)*special.comb(n-i,j-s) for s in range(j+1)) for i in range(8))/16 for j in range(8)]
print('A',A,'B dual',B,'MacWilliams',np.array(Bmw))
p = np.logspace(-3,np.log10(0.5),200)
Pud = sum(A[i]*p**i*(1-p)**(7-i) for i in range(1,8)); Pblk = 1-(1-p)**7-7*p*(1-p)**6; Pun = 1-(1-p)**4
for pp in [1e-3,1e-2,0.1,0.5]:
    print('p=%g Pud=%.3e Pblock(corr)=%.3e Pdetect-fail-none-cmp'%(pp,sum(A[i]*pp**i*(1-pp)**(7-i) for i in range(1,8)),1-(1-pp)**7-7*pp*(1-pp)**6), 'P(any error)=%.3e'%(1-(1-pp)**7), 'uncoded 4-bit word error=%.3e'%(1-(1-pp)**4))
print('Pud(0.5)=',15/128)
fig,ax = plt.subplots(figsize=(5.2,3.3))
ax.loglog(p,Pud,'k-',label='undetected error (detect-only use)'); ax.loglog(p,Pblk,'r--',label='decoding failure (single-error correction)')
ax.loglog(p,Pun,'b-.',label='uncoded 4-bit word'); ax.loglog(p,1-(1-p)**7,'c:',label='any error in 7 bits')
ax.set_xlabel('bit flip probability $p$'); ax.set_ylabel('word-level probability'); ax.legend(fontsize=8,loc='lower right'); ax.set_ylim(1e-10,2)
fig.tight_layout(); fs.save(fig,'ch21_more5_hamming',params=dict(A=A.tolist()))
# (B) QAM vs Shannon
def ber_qam(M,ebn0_db):
    k=np.log2(M); g=10**(ebn0_db/10)
    return 4/k*(1-1/np.sqrt(M))*Qf(np.sqrt(3*k*g/(M-1)))
def mc_ber(M,ebn0_db,N=400000,seed=1):
    rng=np.random.default_rng(seed); k=int(np.log2(M)); m=int(np.sqrt(M)); kk=k//2
    gray=lambda b: b^(b>>1); inv=np.argsort([gray(i) for i in range(m)])  # level index -> gray code
    bits=rng.integers(0,2,(N,k)); 
    def lev(bb):
        g=bb@(1<<np.arange(kk-1,-1,-1)); i=np.array([np.where(np.array([gray(j) for j in range(m)])==v)[0][0] for v in range(m)])[g]; return 2*i-(m-1)
    I=lev(bits[:,:kk]); Qd=lev(bits[:,kk:]); Es=2*(M-1)/3; g=10**(ebn0_db/10); N0=Es/(k*g); s=np.sqrt(N0/2)
    yi=I+s*rng.standard_normal(N); yq=Qd+s*rng.standard_normal(N)
    dec=lambda y: np.clip(np.round((y+(m-1))/2),0,m-1).astype(int)
    gi=np.array([gray(j) for j in range(m)])
    def bitsof(idx): 
        g=gi[idx]; return ((g[:,None]>>np.arange(kk-1,-1,-1))&1)
    est=np.hstack([bitsof(dec(yi)),bitsof(dec(yq))]); return np.mean(est!=bits)
print('--- B')
for M,e in [(4,6),(16,8),(64,12)]: print('M',M,'Eb/N0',e,'formula %.4e MC %.4e'%(ber_qam(M,e),mc_ber(M,e)))
rows=[]
eb=np.linspace(0,30,3001)
for M in [4,16,64,256]:
    k=np.log2(M); f=lambda e: ber_qam(M,e)-1e-5; e5=optimize.brentq(f,0,40); sh=10*np.log10((2**k-1)/k); rows.append((M,k,e5,sh,e5-sh)); print('M=%d eta=%d EbN0@1e-5=%.2f dB Shannon=%.2f dB gap=%.2f dB'%(M,k,e5,sh,e5-sh))
fig,ax=plt.subplots(figsize=(5.2,3.3)); e=np.linspace(0,26,400)
for (M,k,e5,sh,g),c,ls in zip(rows[:3],'krb',fs.LS):
    ax.semilogy(e,ber_qam(M,e),color=c,ls=ls,label='%d-QAM'%M); ax.axvline(sh,color=c,ls=':',lw=0.8)
ax.axhline(1e-5,color='g',lw=0.6); ax.set_ylim(1e-8,1); ax.set_xlim(0,26)
ax.set_xlabel('$E_b/N_0$ (dB)'); ax.set_ylabel('bit error rate'); ax.legend(fontsize=8)
fig.tight_layout(); fs.save(fig,'ch21_more5_qam',params=dict(note='Gray-coded square QAM, nearest-neighbour formula, checked by Monte Carlo'))
# (C) Reed-Solomon
print('--- C')
nn,kk=255,223; t=16
pbit=np.logspace(-4,-1.3,150); ps=1-(1-pbit)**8
Pw=stats.binom.sf(t,nn,ps); Pun_f=1-(1-pbit)**(8*kk)
for pb in [1e-3,3e-3,1e-2]:
    s=1-(1-pb)**8; print('pbit %g ps %.4e mean sym err %.3f Pword %.3e uncoded223B %.3e'%(pb,s,nn*s,stats.binom.sf(t,nn,s),1-(1-pb)**(8*kk)))
# erasures: s erasures and e errors, 2e+s<=32; erasure only probability
for pe in [0.05,0.1,0.125,0.15]: print('erasure prob %.3f word fail %.3e'%(pe,stats.binom.sf(32,nn,pe)))
# threshold: ps where mean errors = t
print('ps where mean=16:',16/255)
fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.loglog(pbit,Pw,'k-',label='RS(255,223), $t=16$'); ax.loglog(pbit,Pun_f,'r--',label='uncoded $223$ bytes'); 
ax.loglog(pbit,stats.binom.sf(8,nn,ps),'b-.',label='RS(255,239), $t=8$ (for comparison)')
ax.set_xlabel('bit flip probability $p$'); ax.set_ylabel('word error probability'); ax.set_ylim(1e-15,2); ax.legend(fontsize=8,loc='lower right')
fig.tight_layout(); fs.save(fig,'ch21_more5_rs',params=dict(n=nn,k=kk))
# (D)
print('--- D'); 
for M,Rc in [(4,0.5),(4,0.75),(16,0.5),(64,0.75)]:
    eta=Rc*np.log2(M); print(M,Rc,'eta=%.2f'%eta,'Eb/N0 = SNR - %.2f dB; Shannon SNR_min=%.2f dB; Eb/N0min=%.2f dB'%(10*np.log10(eta),10*np.log10(2**eta-1),10*np.log10((2**eta-1)/eta)))
print('FER indep 12000 bits BER 1e-5:',1-(1-1e-5)**12000,' 1e-6:',1-(1-1e-6)**12000)
