import numpy as np, zlib, bz2, lzma
import figstyle as fs, matplotlib.pyplot as plt
h=lambda p:-(p*np.log2(p)+(1-p)*np.log2(1-p))
rng=np.random.default_rng(11);a=.1;Hr=h(a);N0=1_000_000
flip=rng.random(N0)<a;x=(np.cumsum(flip)%2).astype(np.uint8)  # symmetric Markov chain, flip prob a
def plug(x,k):  # order-k conditional plug-in entropy (bit/sample)
    n=len(x);ctx=np.zeros(n-k,dtype=np.int64)
    for j in range(k):ctx=ctx*2+x[j:n-k+j]
    nx=x[k:];c=np.zeros((2**k,2));np.add.at(c,(ctx,nx),1);t=c.sum(1,keepdims=True)
    with np.errstate(all='ignore'):l=np.where(c>0,c*np.log2(c/t),0)
    return -l.sum()/(n-k)
def lz78(x):
    d={};w=b'';c=0
    for s in x.tobytes():
        w+=bytes([s])
        if w not in d:d[w]=1;c+=1;w=b''
    c+=(w!=b'');return c*np.log2(max(c,2))/len(x)
def kt(x,k=1):  # adaptive order-k Krichevsky-Trofimov ideal code length
    n=len(x);cnt=np.zeros((2**k,2));L=0;ctx=0
    for i,s in enumerate(x):
        if i>=k:
            q=(cnt[ctx,s]+.5)/(cnt[ctx].sum()+1);L-=np.log2(q);cnt[ctx,s]+=1
        ctx=((ctx*2+s)%(2**k)) if k>0 else 0
    return L/max(n-k,1)
Ns=[10**3,3*10**3,10**4,3*10**4,10**5];R={k:[] for k in('plug0','plug1','plug8','plug16','zlib','lzma','lz78','kt1')}
for N in Ns:
    s=x[:N];R['plug0'].append(plug(s,0));R['plug1'].append(plug(s,1));R['plug8'].append(plug(s,8));R['plug16'].append(plug(s,16))
    R['zlib'].append(8*len(zlib.compress(s.tobytes(),9))/N);R['lzma'].append(8*len(lzma.compress(s.tobytes()))/N);R['lz78'].append(lz78(s));R['kt1'].append(kt(s,1))
print('true rate',Hr)
for k,v in R.items():print(k,np.round(v,3))
fig,ax=plt.subplots(figsize=(5.6,3.6))
sty=[('plug0','k','-','o','order-0 plug-in'),('plug1','r','--','s','order-1 plug-in'),('plug16','b','-.','^','order-16 plug-in'),('zlib','c',':','v','zlib'),('lz78','m','--','D','LZ78 phrase count'),('kt1','g','-','x','adaptive order-1 code')]
for k,c,ls,mk,l in sty:ax.semilogx(Ns,R[k],color=c,ls=ls,marker=mk,ms=4,label=l)
ax.axhline(Hr,color='k',lw=.8,ls=(0,(1,3)));ax.plot([],[],color='k',lw=.8,ls=(0,(1,3)),label='true rate $0.469$')
ax.set_xlabel('record length $N$ (samples)');ax.set_ylabel('estimated bits per sample');ax.set_ylim(.2,1.45);ax.legend(fontsize=7.5,ncol=2,loc='upper right')
fig.tight_layout();fs.save(fig,'ch01_more4_estimators',params=dict(a=a,seed=11))
