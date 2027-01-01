"""BER of repetition and Hamming(7,4) over BSC by Monte Carlo; (7,5) conv code with Viterbi; bounds plot."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(__file__)); import figstyle as fs
from scipy.stats import binom
rng=np.random.default_rng(1)
ps=np.logspace(-2.3,-0.4,14)
G=np.array([[1,0,0,0,1,1,0],[0,1,0,0,1,0,1],[0,0,1,0,0,1,1],[0,0,0,1,1,1,1]])
H=np.array([[1,1,0,1,1,0,0],[1,0,1,1,0,1,0],[0,1,1,1,0,0,1]])
syn2pos={tuple(H[:,j]):j for j in range(7)}
def sim_hamming(p,N=400000):
    m=rng.integers(0,2,(N,4)); c=m@G%2; r=c^(rng.random((N,7))<p); s=r@H.T%2
    idx=(s[:,0]*4+s[:,1]*2+s[:,2]); lut=np.full(8,-1)
    for t,j in syn2pos.items(): lut[t[0]*4+t[1]*2+t[2]]=j
    pos=lut[idx]; e=r.copy(); ok=pos>=0; e[np.where(ok)[0],pos[ok]]^=1
    return np.mean(e[:,:4]!=m)
def sim_rep(p,n,N=400000):
    r=rng.random((N,n))<p; return np.mean(r.sum(1)>n/2)
def conv_sim(p,N=20000,L=60):
    # rate 1/2 (7,5) K=3 hard-decision Viterbi, blocks of L info bits + 2 tail bits
    nxt=np.zeros((4,2),int); out=np.zeros((4,2,2),int)
    for s in range(4):
        for b in (0,1):
            s1,s0=s>>1,s&1; out[s,b]=[(b+s1+s0)%2,(b+s0)%2]; nxt[s,b]=(b<<1)|s1
    err=0; tot=0
    for _ in range(N//200):
        B=200; bits=np.concatenate([rng.integers(0,2,(B,L)),np.zeros((B,2),int)],1)
        s=np.zeros(B,int); tx=np.zeros((B,L+2,2),int)
        for t in range(L+2): tx[:,t]=out[s,bits[:,t]]; s=nxt[s,bits[:,t]]
        rx=tx^(rng.random(tx.shape)<p)
        pm=np.full((B,4),1e9); pm[:,0]=0; bp=np.zeros((B,L+2,4),int); bb=np.zeros((B,L+2,4),int)
        for t in range(L+2):
            new=np.full((B,4),1e9); 
            for st in range(4):
                for b in (0,1):
                    ns=nxt[st,b]; m=pm[:,st]+(out[st,b][None,:]!=rx[:,t]).sum(1)
                    better=m<new[:,ns]; new[:,ns]=np.where(better,m,new[:,ns]); bp[:,t,ns]=np.where(better,st,bp[:,t,ns]); bb[:,t,ns]=np.where(better,b,bb[:,t,ns])
            pm=new
        st=np.zeros(B,int); dec=np.zeros((B,L+2),int)
        for t in range(L+1,-1,-1): dec[:,t]=bb[np.arange(B),t,st]; st=bp[np.arange(B),t,st]
        err+=np.sum(dec[:,:L]!=bits[:,:L]); tot+=B*L
    return err/tot
fig,ax=plt=None,None
import matplotlib.pyplot as plt
fig,ax=plt.subplots()
ax.loglog(ps,ps,'k-',label='uncoded')
ps_r=ps
for n,c,ls in [(3,'r','--'),(5,'b','-.')]:
    sim=[sim_rep(p,n) for p in ps]; th=[binom.sf(n//2,n,p) for p in ps]
    ax.loglog(ps,th,c,ls=ls,label=f'repetition $n={n}$ (rate {1}/{n})'); ax.loglog(ps,sim,c+'o',ms=3)
sim=[sim_hamming(p) for p in ps]; ax.loglog(ps,sim,'cs',ms=4,label='Hamming (7,4), simulation, info-bit BER')
pc=np.logspace(-2.3,-0.9,8); ax.loglog(pc,[max(conv_sim(p),1e-6) for p in pc],'m^',ms=4,label='conv. (7,5), Viterbi, simulation')
ax.set_xlabel('channel flip probability $\\delta$'); ax.set_ylabel('bit error rate after decoding'); ax.set_ylim(1e-6,1); ax.legend(loc='upper left')
fs.save(fig,'ch21_ber',source_data=['Monte Carlo'],params=dict(seed=1))
print(sim[:3], [binom.sf(1,3,p) for p in ps[:3]])
