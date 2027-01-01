import numpy as np, zlib
import figstyle as fs, matplotlib.pyplot as plt
rng=np.random.default_rng(3);n=512
kx=np.fft.fftfreq(n)*n;K=np.hypot(*np.meshgrid(kx,kx));A=np.where(K>0,K,1.0)**(-5/6-1/2)*(K>0)*(K<n/4)
u=np.fft.ifft2(A*np.exp(2j*np.pi*rng.random((n,n)))).real;u=(u/u.std()).astype(np.float32)
bits=np.unpackbits(u.view(np.uint32).ravel().view(np.uint8).reshape(-1,4)[:,::-1],axis=1)   # col0 = MSB (sign)
p=bits.mean(0);hb=lambda p:np.where((p>0)&(p<1),-(p*np.log2(np.clip(p,1e-300,1))+(1-p)*np.log2(np.clip(1-p,1e-300,1))),0)
Hb=hb(p);print('sum of per-bit entropies',Hb.sum(),'of 32');print('sign',Hb[0],'exp',Hb[1:9].round(2),'sumexp',Hb[1:9].sum(),'mant first',Hb[9:13].round(3),'mant last',Hb[-3:].round(3))
raw=u.tobytes();print('zlib float32 ratio',len(raw)/len(zlib.compress(raw,9)))
q=np.clip(np.round(u/ (8/4096)),-2048,2047).astype(np.int16).astype('>i2');qb=q.tobytes();print('zlib 12-bit-in-int16 ratio vs 12 bit',(q.size*12/8)/len(zlib.compress(qb,9)),'vs int16',len(qb)/len(zlib.compress(qb,9)))
# entropy of quantised 12-bit values
v,c=np.unique(q,return_counts=True);pq=c/c.sum();print('H quantised',-(pq*np.log2(pq)).sum(),'gauss pred',0.5*np.log2(2*np.pi*np.e)+9)
# conditional: previous-neighbour residual (predictive) entropy
d=np.diff(q.astype(np.int32),axis=1).ravel();v,c=np.unique(d,return_counts=True);pd=c/c.sum();print('H diff',-(pd*np.log2(pd)).sum())
fig,ax=plt.subplots(figsize=(6.2,3.0));ax.bar(np.arange(32),Hb,color='0.75',edgecolor='k');ax.axvline(.5,color='r',ls='--');ax.axvline(8.5,color='b',ls='--')
ax.set_xlabel('bit position in the float32 word');ax.set_ylabel('entropy of that bit (bits)');ax.set_ylim(0,1.1)
fig.tight_layout();fs.save(fig,'ch01_more3_bitplane',params=dict(n=n,seed=3))
