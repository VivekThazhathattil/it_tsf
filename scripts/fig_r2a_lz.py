"""ch01 jq: LZ78 compression ratio versus sequence length for a Markov source (entropy rate 0.469 bit)."""
import numpy as np, math, zlib, figstyle as fs
import matplotlib.pyplot as plt
rng=np.random.default_rng(1)
def lz78_count(s):
    d={'':0};w='';c=0
    for ch in s:
        if w+ch in d:w+=ch
        else:d[w+ch]=len(d);c+=1;w=''
    return c+(1 if w else 0)
ns=[10**2,3*10**2,10**3,3*10**3,10**4,3*10**4,10**5,3*10**5,10**6];r=[];z=[]
for n in ns:
    x=(np.cumsum(rng.random(n)<0.1)%2).astype(np.uint8);c=lz78_count(''.join(map(str,x)))
    r.append(c*(math.ceil(math.log2(c+1))+1)/n);z.append(len(zlib.compress(np.packbits(x).tobytes(),9))*8/n)
H=-0.1*math.log2(0.1)-0.9*math.log2(0.9)
fig,ax=plt.subplots(figsize=(5.2,3.2))
ax.semilogx(ns,r,'ko-',ms=3,label='LZ78 (phrase count $\\times$ pointer bits)')
ax.semilogx(ns,z,'bs--',ms=3,label='zlib level 9')
ax.axhline(H,color='r',ls='-.',label='entropy rate $0.469$')
ax.set_xlabel('sequence length $n$');ax.set_ylabel('bits per symbol');ax.set_ylim(0,1.4);ax.legend(loc='upper right')
fig.tight_layout();print(fs.save(fig,'ch01_jq_lz',params=dict(flip=0.1,seed=1),source_data=['simulated symmetric binary Markov chain']))
