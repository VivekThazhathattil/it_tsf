import numpy as np, itertools
from math import log2, comb
import figstyle as fs, matplotlib.pyplot as plt
# ---- Q1 capacity via inverse
def Hrow(W):return np.array([-sum(p*log2(p) for p in r if p>0) for r in W])
def ba(W,it=20000):
    m=W.shape[0];pi=np.ones(m)/m
    for _ in range(it):
        q=pi@W;D=np.array([sum(W[x,y]*log2(W[x,y]/q[y]) for y in range(W.shape[1]) if W[x,y]>0) for x in range(m)])
        pi=pi*2**D;pi/=pi.sum()
    q=pi@W;D=np.array([sum(W[x,y]*log2(W[x,y]/q[y]) for y in range(W.shape[1]) if W[x,y]>0) for x in range(m)]);return float(pi@D),pi
def inv_formula(W):
    t=-np.linalg.solve(W,Hrow(W));C=log2((2.0**t).sum());q=2.0**(t-C);pi=np.linalg.solve(W.T,q);return C,pi
ex={'BSC(0.11)':np.array([[.89,.11],[.11,.89]]),'Z-channel(1/2)':np.array([[1,0],[.5,.5]]),
 'ternary':np.array([[.8,.1,.1],[.1,.8,.1],[.2,.2,.6]]),
 'unused input':np.array([[.9,.1,0],[.05,.9,.05],[.5,.3,.2]])}
for k,W in ex.items():
    C,pi=inv_formula(W);Cb,pib=ba(W);print(k,'formula C',C,'pi',np.round(pi,4),'| BA C',Cb,'pi',np.round(pib,4))
# ---- Q2 Hamming(7,4)
G=np.array([[1,0,0,0,0,1,1],[0,1,0,0,1,0,1],[0,0,1,0,1,1,0],[0,0,0,1,1,1,1]]);Hm=np.array([[0,1,1,1,1,0,0],[1,0,1,1,0,1,0],[1,1,0,1,0,0,1]])
cw=np.array([(np.array(m)@G)%2 for m in itertools.product([0,1],repeat=4)]);assert not ((cw@Hm.T)%2).any()
def decode_ok(T,S):
    # transmit all-zero word; errors at T, erasures at S; unique nearest codeword on unerased positions?
    r=np.zeros(7,int);r[list(T)]=1;keep=[i for i in range(7) if i not in S]
    d=((cw[:,keep]!=r[keep]).sum(1));best=d.min();return (d==best).sum()==1 and np.all(cw[d.argmin()]==0)
tab={}
for t in range(0,4):
    for s in range(0,5):
        tot=bad=0
        for S in itertools.combinations(range(7),s):
            rest=[i for i in range(7) if i not in S]
            for T in itertools.combinations(rest,t):tot+=1;bad+=not decode_ok(T,S)
        tab[(t,s)]=(tot,bad)
for t in range(4):print('t',t,[f"{tab[(t,s)][1]}/{tab[(t,s)][0]}" for s in range(5)])
eps=0.1
amb=lambda e:sum(comb(7,j)*e**j*(1-e)**(7-j)*(1 if j>=4 else (7/35 if j==3 else 0)) for j in range(8))
print('P(ambiguous) eps .1',amb(.1),'uncoded some of 4 bits erased',1-.9**4)
d=.1;print('BSC .1 two or more flips',1-(1-d)**7-7*d*(1-d)**6)
# simple check of 3-erasure count: dependent column triples of H
dep=sum(1 for S in itertools.combinations(range(7),3) if np.linalg.matrix_rank(Hm[:,list(S)])<3);print('dependent triples',dep)
es=np.linspace(0.005,0.5,100);fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.semilogy(es,[amb(e) for e in es],'k-',label='(7,4) Hamming code on BEC($\\varepsilon$): ambiguity')
ax.semilogy(es,[1-(1-e)**7-7*e*(1-e)**6 for e in es],'r--',label='(7,4) Hamming code on BSC($\\delta$): block error')
ax.semilogy(es,[1-(1-e)**4 for e in es],'b-.',label='uncoded, 4 bits on BEC (some bit erased)');ax.set_xlabel('$\\varepsilon$ or $\\delta$');ax.set_ylabel('probability');ax.legend(fontsize=7.5,loc='lower right')
fig.tight_layout();fs.save(fig,'ch04_more5_hamerase',params={})
# ---- Q3 random linear code over BEC, exact
def pfail(n,k,e):
    tot=0.0
    for m in range(n+1):
        pm=comb(n,m)*(1-e)**m*e**(n-m)
        if m<k:tot+=pm
        else:
            full=np.prod([1-2.0**(i-m) for i in range(k)]);tot+=pm*(1-full)
    return tot
def rank2(A):
    A=A.copy();r=0
    for c in range(A.shape[1]):
        p=[i for i in range(r,A.shape[0]) if A[i,c]]
        if not p:continue
        A[[r,p[0]]]=A[[p[0],r]]
        for i in range(A.shape[0]):
            if i!=r and A[i,c]:A[i]^=A[r]
        r+=1
        if r==A.shape[0]:break
    return r
rng=np.random.default_rng(4);n,k,e=32,16,0.5;bad=0;T=6000
for _ in range(T):
    G_=rng.integers(0,2,(k,n)).astype(np.uint8);keep=rng.random(n)>e;bad+= rank2(G_[:,keep])<k
print('MC n32 k16 eps .5',bad/T,'exact',pfail(32,16,.5))
fig,ax=plt.subplots(figsize=(5.2,3.3))
for n_,c,ls in zip((16,32,64,128,256),'krbcm',('-','--','-.',':',(0,(5,1,1,1)))):
    Rs=np.arange(1,int(0.8*n_)+1);ax.plot(Rs/n_,[pfail(n_,k_,0.5) for k_ in Rs],color=c,ls=ls,label=f'$n={n_}$')
ax.axvline(0.5,color='g',ls=':',lw=1);ax.set_yscale('log');ax.set_ylim(1e-6,1.5);ax.set_xlabel('rate $R=k/n$');ax.set_ylabel('block failure probability');ax.legend(fontsize=8,loc='lower right')
fig.tight_layout();fs.save(fig,'ch04_more5_randlin',params=dict(eps=0.5))
for n_ in (32,64,128,256):print(n_,[round(pfail(n_,int(round(R*n_)),0.5),6) for R in (0.4,0.45,0.5,0.55,0.6)])
