import os,sys,zlib,bz2,lzma; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.optimize import linprog
# ---- D interleaving on Gilbert-Elliott
rng=np.random.default_rng(5)
def ge(nbits,pGB=0.01,pBG=0.1,dG=0.001,dB=0.3):
    u=rng.random(nbits);s=np.zeros(nbits,bool);st=False
    for i in range(nbits):
        st=(u[i]<pGB) if not st else not(u[i]<pBG); s[i]=st
    pe=np.where(s,dB,dG);return rng.random(nbits)<pe
pGB,pBG,dG,dB=0.01,0.1,0.001,0.3
piB=pGB/(pGB+pBG);dbar=piB*dB+(1-piB)*dG
Dlist=[1,2,4,8,16,32,64,128];nb=2_000_000
nb=(nb//(7*128))*7*128;e=ge(nb)
print('mean err',e.mean(),dbar)
res=[]
for D in Dlist:
    # write D codewords as rows (length 7), transmit column by column: transmitted order index t -> (col=t//D,row=t%D)
    blk=nb//(7*D)*(7*D);E=e[:blk].reshape(-1,7*D)  # received positions in a super-block
    # position t within super-block belongs to codeword row t%D, col t//D? -> reshape (7,D): [col,row]
    Er=E.reshape(-1,7,D);w=Er.sum(1)  # weight per codeword
    res.append((w>=2).mean())
iid=1-(1-dbar)**7-7*dbar*(1-dbar)**6
fig,ax=plt.subplots(figsize=(5.2,3.4))
ax.semilogx(Dlist,res,'k-o',ms=4,label='Hamming (7,4), burst channel');ax.axhline(iid,color='r',ls='--',label='same mean error rate, independent errors')
ax.axhline(1-(1-dbar)**4,color='b',ls='-.',label='uncoded 4 bits, burst channel (any error)')
ax.set_xlabel('interleaver depth $D$ (codewords)');ax.set_ylabel('block error probability');ax.legend(fontsize=7,loc='lower center',bbox_to_anchor=(0.5,1.02));ax.set_ylim(0,0.12)
fig.tight_layout()
fs.save(fig,'ch21_more_interleave',params=dict(pGB=pGB,pBG=pBG,dG=dG,dB=dB,nbits=nb))
print('interleave',dict(zip(Dlist,np.round(res,4))),'iid',iid,'dbar',dbar)
# ---- E compressors
def entropy_rate_markov(P):
    w,v=np.linalg.eig(P.T);pi=np.real(v[:,np.argmax(np.real(w))]);pi/=pi.sum()
    return -np.sum(pi[:,None]*P*np.log2(P)),pi
P=np.array([[.7,.15,.1,.05],[.1,.6,.2,.1],[.05,.15,.7,.1],[.2,.1,.1,.6]]);Hr,pi=entropy_rate_markov(P)
H0=-np.sum(pi*np.log2(pi))
def gen(n):
    u=rng.random(n);x=np.zeros(n,np.uint8);s=0;cp=np.cumsum(P,1)
    for i in range(n): s=int(np.searchsorted(cp[s],u[i]));s=min(s,3);x[i]=s
    return x
Nmax=300000;x=gen(Nmax);ns=[100,300,1000,3000,10000,30000,100000,300000]
fig,ax=plt.subplots(figsize=(5.2,3.4));r={}
for name,fn,c,l in [('zlib (LZ77+Huffman)',lambda b:zlib.compress(b,9),'k','-'),('bz2 (BWT)',lambda b:bz2.compress(b,9),'r','--'),('lzma',lambda b:lzma.compress(b),'b','-.')]:
    # pack 4 symbols per byte (2 bits each) so the raw size is 2 bit/symbol
    vals=[]
    for n in ns:
        by=x[:n].tobytes()
        vals.append(8*len(fn(by))/n)
    ax.semilogx(ns,vals,c+l+'o',ms=3,label=name);r[name]=vals
ax.axhline(Hr,color='g',ls=':',label=f'entropy rate $={Hr:.3f}$ bit/symbol');ax.axhline(H0,color='m',ls=(0,(5,1,1,1,1,1)),label=f'zeroth-order entropy $={H0:.3f}$')
ax.set_xlabel('record length $n$ (symbols)');ax.set_ylabel('compressed size (bit per symbol)');ax.legend(fontsize=7,loc='upper right');ax.set_ylim(1,4)
fig.tight_layout()
fs.save(fig,'ch21_more_compressors',params=dict(P=P.tolist(),seed=5))
print('Hr',Hr,'H0',H0,{k:np.round(v,3) for k,v in r.items()})
# ---- F LDPC irregular LP on BEC
dc=8;Dmax=30;xg=np.linspace(1e-4,1,3000);rho=lambda y:y**(dc-1)
def thresh(dc,Dmax,regular=None):
    iv=np.arange(2,Dmax+1);A=(1-rho(1-xg))[:,None]**(iv-1)[None,:]
    # maximise sum mu s.t. A mu <= x ; sum mu_i (1/i-2/dc)=0 ; mu>=0
    res=linprog(-np.ones(len(iv)),A_ub=A,b_ub=xg,A_eq=[(1/iv-2/dc)],b_eq=[0],bounds=(0,None),method='highs')
    mu=res.x;eps=mu.sum();return eps,iv,mu/eps
eps_irr,iv,lam=thresh(dc,Dmax)
print('irregular threshold',eps_irr,'support',{int(i):round(float(l),4) for i,l in zip(iv,lam) if l>1e-6})
# regular (3,6),(4,8),(5,10)
def reg_thresh(dv,dcr):
    f=lambda e: np.min(xg-e*(1-(1-xg)**(dcr-1))**(dv-1))
    from scipy.optimize import brentq
    return brentq(f,0.05,0.9)
for dv,dcr in [(3,6),(4,8),(5,10)]: print('regular',dv,dcr,reg_thresh(dv,dcr))
lam_f=lambda y:sum(l*y**(i-1) for i,l in zip(iv,lam))
yy=np.linspace(0,1,2000);ee=eps_irr*0.995
f36=lambda e:e*(1-(1-yy)**5)**2
fig,ax=plt.subplots(figsize=(5.2,3.4))
ax.axhline(0,color='0.6',lw=0.8)
ax.plot(yy,yy-f36(0.42),'b-.',label='$(3,6)$, $\\epsilon=0.42$');ax.plot(yy,yy-f36(0.44),'r--',label='$(3,6)$, $\\epsilon=0.44$')
ax.plot(yy,yy-ee*np.array([lam_f(1-(1-v)**(dc-1)) for v in yy]),'k-',label=f'irregular, $\\epsilon={ee:.3f}$')
ax.set_xlim(0,0.7);ax.set_ylim(-0.02,0.2);ax.set_xlabel('erasure probability $x$ of messages');ax.set_ylabel('$x-\\epsilon\\lambda(1-\\rho(1-x))$');ax.legend(fontsize=8,loc='upper left')
fig.tight_layout()
fs.save(fig,'ch21_more_ldpc_tunnel',params=dict(dc=dc,Dmax=Dmax))
