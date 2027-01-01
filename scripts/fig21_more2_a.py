import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt
from scipy.stats import norm
rng=np.random.default_rng(21)
Q=norm.sf
# A polarization martingale
eps=0.5;nmax=20
z=np.array([eps]);frac=[];ECs=[];vs=[]
for n in range(nmax+1):
    c=1-z;frac.append(np.mean((c>0.01)&(c<0.99)));ECs.append(c.mean());vs.append(np.mean(c*(1-c)))
    if n<nmax: z=np.concatenate([2*z-z**2,z**2]) if False else np.stack([2*z-z**2,z**2],1).ravel()
print('frac unpolarised n=0,5,10,15,20',[frac[i] for i in (0,5,10,15,20)]);print('E C',ECs[0],ECs[10],ECs[20],'E C(1-C)',vs[0],vs[5],vs[10],vs[20])
fig,ax=plt.subplots(1,2,figsize=(8.4,3.4))
for r,(c,l) in enumerate(zip('krbcmg',['-','--','-.',':','-','--'])):
    zz=eps;path=[1-zz]
    for n in range(14):
        zz=2*zz-zz**2 if rng.random()<.5 else zz**2;path.append(1-zz)
    ax[0].plot(range(15),path,c+l,marker='o',ms=2.5)
ax[0].set_xlabel('polarisation level $n$ ($N=2^n$)');ax[0].set_ylabel('capacity $C_n$ along a random path');ax[0].set_ylim(-0.03,1.03)
ax[1].semilogy(range(nmax+1),frac,'k-o',ms=3,label='fraction with $0.01<C<0.99$');ax[1].semilogy(range(nmax+1),vs,'r--s',ms=3,label='$\\mathbb{E}[C_n(1-C_n)]$')
ax[1].set_xlabel('polarisation level $n$');ax[1].set_ylabel('fraction / mean');ax[1].legend(fontsize=8)
fig.tight_layout()
fs.save(fig,'ch21_more2_polmart',params=dict(eps=eps,nmax=nmax))
# B tanh rule
def box(a,b): return 2*np.arctanh(np.tanh(a/2)*np.tanh(b/2))
def ms(a,b): return np.sign(a)*np.sign(b)*np.minimum(abs(a),abs(b))
N=4000000;L1=rng.uniform(-6,6,N);L2=rng.uniform(-6,6,N)
sig=lambda L:1/(1+np.exp(-L))
b1=rng.random(N)<sig(L1);b2=rng.random(N)<sig(L2) # True means bit 0
x0=(b1==b2)  # xor = 0
pred_e=box(L1,L2);pred_m=ms(L1,L2)
bins=np.linspace(-6,6,25);ctr=0.5*(bins[1:]+bins[:-1])
def emp(pred):
    out=[]
    for lo,hi in zip(bins[:-1],bins[1:]):
        m=(pred>=lo)&(pred<hi);pm=np.mean(x0[m]) if m.sum()>2000 else np.nan;out.append(np.log(pm/(1-pm)))
    return np.array(out)
def mp(pred):
    return np.array([pred[(pred>=lo)&(pred<hi)].mean() if ((pred>=lo)&(pred<hi)).sum()>2000 else np.nan for lo,hi in zip(bins[:-1],bins[1:])])
ee=emp(pred_e);em=emp(pred_m);me=mp(pred_e);mm=mp(pred_m)
fig,ax=plt.subplots(1,2,figsize=(8.4,3.4))
t=np.linspace(-6,6,200);ax[0].plot(t,box(t,3.0),'k-',label='exact $2\\tanh^{-1}(\\tanh\\frac{L_1}{2}\\tanh\\frac{3}{2})$');ax[0].plot(t,ms(t,3.0),'r--',label='min-sum');ax[0].set_xlabel('$L_1$ (with $L_2=3$)');ax[0].set_ylabel('check-node output $L$');ax[0].legend(fontsize=8,loc='upper left')
ax[1].plot([-6,6],[-6,6],'k:',label='ideal');ax[1].plot(me,ee,'ko',ms=3,label='exact rule');ax[1].plot(mm,em,'rs',ms=3,label='min-sum')
ax[1].set_xlabel('LLR claimed by the rule');ax[1].set_ylabel('LLR measured by Monte Carlo');ax[1].legend(fontsize=8,loc='upper left')
fig.tight_layout()
fs.save(fig,'ch21_more2_tanh',params=dict(N=N))
print('box(2,3)',box(2,3),'ms',ms(2,3),'box(4,4)',box(4,4),'box(1,1)',box(1,1),'ms 1')
print('calibration max abs err exact',np.nanmax(abs(ee-me)[abs(me)<4]),'minsum',np.nanmax(abs(em-mm)[abs(mm)<4]),'minsum overclaim at claimed ~',mm[-1],em[-1],'exact',me[-1],ee[-1])
# C Hamming BER/FER
G=np.array([[1,0,0,0,1,1,0],[0,1,0,0,0,1,1],[0,0,1,0,1,1,1],[0,0,0,1,1,0,1]]);Hm=np.hstack([G[:,4:].T,np.eye(3,dtype=int)])
syn2err={}
for i in range(7):
    e=np.zeros(7,int);e[i]=1;syn2err[tuple(Hm@e%2)]=i
Eb=np.arange(2,9.01,1.0);R=4/7
ber_u=Q(np.sqrt(2*10**(Eb/10)));p=Q(np.sqrt(2*R*10**(Eb/10)))
fer=1-((1-p)**7+7*p*(1-p)**6);fer_u=1-(1-ber_u)**4
ber_c=[]
for e_dB,pp in zip(Eb,p):
    M=2000000;msg=rng.integers(0,2,(M,4));cw=msg@G%2;flip=rng.random((M,7))<pp;r=(cw+flip)%2
    s=(r@Hm.T)%2;key=s[:,0]*4+s[:,1]*2+s[:,2]
    lut=np.full(8,-1);
    for k,i in syn2err.items(): lut[k[0]*4+k[1]*2+k[2]]=i
    idx=lut[key];corr=r.copy();m=idx>=0;corr[np.where(m)[0],idx[m]]^=1
    ber_c.append(np.mean(corr[:,:4]!=msg))
ber_c=np.array(ber_c)
fig,ax=plt.subplots(figsize=(5.2,3.4))
ax.semilogy(Eb,ber_u,'k-',label='uncoded BER');ax.semilogy(Eb,ber_c,'r--o',ms=3,label='Hamming(7,4) BER (hard decision)');ax.semilogy(Eb,fer,'b-.',label='Hamming(7,4) frame error rate');ax.semilogy(Eb,fer_u,'g:',label='uncoded 4-bit frame error rate')
ax.set_ylim(1e-5,1);ax.set_xlabel('$E_b/N_0$ (dB)');ax.set_ylabel('error probability');ax.legend(fontsize=8,loc='lower left')
fig.tight_layout()
fs.save(fig,'ch21_more2_berfer',params=dict(M=2000000))
for e_dB,a,b,c,d,pp in zip(Eb,ber_u,ber_c,fer,fer_u,p): print(e_dB,'unc %.3e cod %.3e fer %.3e feru %.3e p %.3e'%(a,b,c,d,pp))
print('Es/N0 offset dB',10*np.log10(R))
# D CRC8
poly=0x107;Lm=72
rem=[]
for i in range(Lm):
    v=1<<i
    for b in range(v.bit_length()-1,7,-1):
        if v>>b&1: v^=poly<<(b-8)
    rem.append(v)
rem=np.array(rem,dtype=np.int64)
def rems(bits): return np.bitwise_xor.reduce(np.where(bits,rem[None,:],0),axis=1)
ps=np.logspace(-3,np.log10(0.5),16);und=[]
for pp in ps:
    M=2000000;e=rng.random((M,Lm))<pp;nz=e.any(1);r=rems(e);und.append(np.sum((r==0)&nz)/M)
und=np.array(und)
bl=np.arange(1,25);ub=[]
for b in bl:
    M=200000;e=np.zeros((M,Lm),bool);st=rng.integers(0,Lm-b+1,M)
    pat=rng.random((M,b))<.5;pat[:,0]=True;pat[:,-1]=True
    if b==1: pat[:]=True
    for j in range(b): e[np.arange(M),st+j]=pat[:,j]
    ub.append(np.mean(rems(e)==0))
fig,ax=plt.subplots(1,2,figsize=(8.4,3.4))
ax[0].loglog(ps,und,'ko-',ms=3,label='simulated');ax[0].axhline(2**-8,color='r',ls='--',label='$2^{-8}=0.0039$')
ax[0].set_xlabel('bit-flip probability $p$ (BSC)');ax[0].set_ylabel('undetected-error probability');ax[0].legend(fontsize=8,loc='lower right')
ax[1].semilogy(bl,np.maximum(ub,1e-6),'bs',ms=3,label='simulated');ax[1].semilogy(bl,np.where(bl<=8,1e-6,np.where(bl==9,2.**-7,2.**-8)),'r--',label='theory');
ax[1].set_xlabel('burst length $b$ (bits)');ax[1].set_ylabel('fraction of bursts undetected');ax[1].legend(fontsize=8,loc='center right');ax[1].set_ylim(5e-7,1e-1)
fig.tight_layout()
fs.save(fig,'ch21_more2_crc',params=dict(poly='x^8+x^2+x+1',frame=72))
print('crc und',list(zip(ps[:16:3],und[::3])));print('burst',[(b,u) for b,u in zip(bl,ub)])
# E ML vs MAP
s=1.5;sm=np.linspace(-9,9,400)
fig,ax=plt.subplots(1,2,figsize=(8.4,3.4))
for p0,c,l in [(0.5,'k','-'),(0.9,'r','--'),(0.99,'b','-.')]:
    ax[0].plot(sm,1/(1+np.exp(-(2*sm/s**2+np.log(p0/(1-p0))))),c+l,label=f'$\\pi_0={p0}$')
ax[0].set_xlabel('$\\sum_{i=1}^3y_i$');ax[0].set_ylabel('posterior $\\Pr(b=0\\,|\\,\\sum y)$');ax[0].legend(fontsize=8,loc='upper left')
pi0=np.linspace(0.01,0.99,200)
for s,c,l in [(1.5,'k','-'),(1.0,'r','--')]:
    pml=Q(np.sqrt(3)/s)*np.ones_like(pi0);t=-(s**2/2)*np.log(pi0/(1-pi0))
    pmap=pi0*norm.cdf((t-3)/(s*np.sqrt(3)))+(1-pi0)*Q((t+3)/(s*np.sqrt(3)))
    ax[1].plot(pi0,pml,c+l,label=f'ML, $\\sigma={s}$');ax[1].plot(pi0,pmap,c+':',lw=2,label=f'MAP, $\\sigma={s}$');
    if s==1.5:
        for q in (0.5,0.9,0.99): i=np.argmin(abs(pi0-q));print('s',s,'pi0',pi0[i],'ML',pml[i],'MAP',pmap[i],'thr',t[i])
ax[1].set_xlabel('prior probability $\\pi_0$ of bit $0$');ax[1].set_ylabel('bit error probability');ax[1].legend(fontsize=7,loc='upper center',ncol=2);ax[1].set_ylim(0,0.3)
fig.tight_layout()
fs.save(fig,'ch21_more2_mlmap')
