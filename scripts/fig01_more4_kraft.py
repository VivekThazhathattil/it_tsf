import numpy as np
import figstyle as fs, matplotlib.pyplot as plt
rng=np.random.default_rng(2);code={'a':'0','b':'01','c':'11'};pr=[.5,.25,.25]
# exact delay: bits that must be read, after the first 0, until the first symbol is decided = run length k of ones + 1
def tail(K):  # P(k>=K) for k = run of ones after the leading 0
    # first symbol a (1/2): k=2m with prob (1/4)^m(3/4); first b (1/4): k=1+2m
    return sum(.5*(.25**m)*.75*(2*m>=K) for m in range(60))+sum(.25*(.25**m)*.75*(1+2*m>=K) for m in range(60))
# first symbol is 'c' (1/4) is decided at once (starts with 1); condition on starting with 0 -> normalise by 3/4
Ks=np.arange(0,13);ex=np.array([tail(K)/.75 for K in Ks])
M=400000;sym=rng.choice(3,size=(M,40),p=pr);cw=np.array(['0','01','11']);ks=[];nz=0
for r in sym[:60000]:
    s=''.join(cw[r])
    if s[0]!='0':continue
    k=0
    while k+1<len(s) and s[k+1]=='1':k+=1
    ks.append(k)
ks=np.array(ks);sim=np.array([(ks>=K).mean() for K in Ks]);print('P(delay>=K | start 0) exact',np.round(ex,4));print('sim',np.round(sim,4))
print('Kraft sum',.5+.25+.25)
fig,ax=plt.subplots(figsize=(5,3.3))
ax.semilogy(Ks,ex,'k-',label='exact');ax.semilogy(Ks,sim,'ro',mfc='none',label='simulation, $60\\,000$ messages')
ax.set_xlabel('$K$ (number of $1$s after the leading $0$)');ax.set_ylabel('Prob(still undecided after $K$ ones)');ax.legend()
fig.tight_layout();fs.save(fig,'ch01_more4_kraft',params=dict(seed=2))
