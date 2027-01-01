import numpy as np
import figstyle as fs, matplotlib.pyplot as plt
# hidden two-state Markov chain S (stay prob 1-a), observed X = S flipped with prob e
a,e=.05,.1;T=np.array([[1-a,a],[a,1-a]]);pi=np.array([.5,.5])
E=lambda x:np.diag([1-e if x==0 else e,e if x==0 else 1-e])  # emission diag for symbol x (state 0 emits 0 w.p. 1-e)
nmax=16
# alpha[seq, s1, sn] joint prob of sequence, first state s1, current state sn
al=np.zeros((2,2,2))
for x in (0,1):
    for s in (0,1):al[x,s,s]=pi[s]*E(x)[s,s]
Hn=[];Hc=[];Hlow=[]
def ent(p):p=p[p>0];return -(p*np.log2(p)).sum()
cur=al.copy()
for n in range(1,nmax+1):
    if n>1:
        new=np.zeros((cur.shape[0]*2,2,2))
        for x in (0,1):
            blk=np.einsum('qab,bc->qac',cur,T)*np.diag(E(x))[None,None,:]
            new[x::2]=blk  # last symbol is least significant
        cur=new
    Px=cur.sum((1,2));Pxs1=cur.sum(2)  # (seq,s1)
    Hn.append(ent(Px));Hjoint=ent(Pxs1.ravel());Hs1=ent(Pxs1.sum(0))
    Hlow.append(Hjoint-Hs1)  # H(X^n|S1)
Hn=np.array(Hn);Hlow=np.array(Hlow)
Hc=np.diff(np.concatenate([[0],Hn]));Hcl=np.diff(np.concatenate([[0],Hlow]))
ns=np.arange(1,nmax+1);print('H_n/n',np.round(Hn/ns,4));print('upper H(Xn|X^n-1)',np.round(Hc,5));print('lower H(Xn|X^n-1,S1)',np.round(Hcl,5))
# simulated sample, plug-in block entropies
rng=np.random.default_rng(8);Nn=100000
s=np.zeros(Nn,int);s[0]=rng.integers(2)
fl=rng.random(Nn)<a
for i in range(1,Nn):s[i]=s[i-1]^fl[i]
x=s^(rng.random(Nn)<e).astype(int);Hs=[]
for n in ns:
    k=np.zeros(Nn-n+1,dtype=np.int64)
    for j in range(n):k=k*2+x[j:Nn-n+1+j]
    c=np.bincount(k);c=c[c>0]/len(k);Hs.append(-(c*np.log2(c)).sum())
Hs=np.array(Hs);Hsc=np.diff(np.concatenate([[0],Hs]));print('plug-in cond',np.round(Hsc,4))
fig,ax=plt.subplots(figsize=(5.6,3.6))
ax.plot(ns,Hn/ns,'k-o',ms=3,label='$H(X^n)/n$ (exact)');ax.plot(ns,Hc,'r--s',ms=3,label='$H(X_n|X^{n-1})$ (exact)');ax.plot(ns,Hcl,'b-.^',ms=3,label='$H(X_n|X^{n-1},S_1)$ (exact lower bound)')
ax.plot(ns,Hsc,'m:v',ms=3,label='plug-in estimate of $H(X_n|X^{n-1})$, $N=10^5$')
ax.set_xlabel('block length $n$');ax.set_ylabel('bits per sample');ax.set_ylim(.55,1.05);ax.legend(fontsize=7.5,loc='upper right')
fig.tight_layout();fs.save(fig,'ch02_more4_blockent',params=dict(a=a,e=e,N=Nn))
