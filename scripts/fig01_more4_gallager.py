import numpy as np, heapq
import figstyle as fs, matplotlib.pyplot as plt
H=lambda p:-(p[p>0]*np.log2(p[p>0])).sum()
def huff(p):
    h=[(x,i,[i]) for i,x in enumerate(p)];heapq.heapify(h);L=np.zeros(len(p));c=len(p)
    while len(h)>1:
        a=heapq.heappop(h);b=heapq.heappop(h)
        for i in a[2]+b[2]:L[i]+=1
        heapq.heappush(h,(a[0]+b[0],c,a[2]+b[2]));c+=1
    return (p*L).sum()
rng=np.random.default_rng(3);pm=[];red=[]
for m in (2,3,4,6,8,16):
    for _ in range(1500):
        p=rng.dirichlet(np.ones(m)*rng.choice([.2,.5,1,3]));pm.append(p.max());red.append(huff(p)-H(p))
pm=np.array(pm);red=np.array(red);print('max excess over bound p+0.086:',(red-(pm+.086)).max(),'max redundancy',red.max())
# binary source
pb=np.linspace(1e-4,.5,400);rb=1+0*pb-np.array([H(np.array([q,1-q])) for q in pb])
# dyadic and worst-case known pmf
for p in ([.5,.25,.125,.125],[.6,.3,.1],[.9,.1],[.7,.2,.1],[.45,.45,.1]):
    p=np.array(p);print(p,'H',H(p),'Lhuff',huff(p),'red',huff(p)-H(p),'pmax+.086',p.max()+.086)
# sup of redundancy at fixed pmax: scan 3-symbol
bp=np.linspace(.34,.999,300);best=[]
for pmx in bp:
    mx=0
    for q in np.linspace(0,1-pmx,200):
        p=np.array([pmx,q,1-pmx-q]);p=p[p>0]
        if p.max()>pmx+1e-9: continue
        mx=max(mx,huff(p)-H(p))
    best.append(mx)
fig,ax=plt.subplots(figsize=(5.4,3.6))
ax.plot(pm,red,'.',color='c',ms=2,label='random pmfs ($2$ to $16$ symbols)')
ax.plot(1-pb,rb,'k-',label='binary source')
ax.plot(bp,best,'b-.',label='worst case found, $3$ symbols')
x=np.linspace(0,1,50);ax.plot(x,x+.086,'r--',label=r'bound $p_{\max}+0.086$')
ax.set_xlim(0,1);ax.set_ylim(0,1.05);ax.set_xlabel('largest probability $p_{\\max}$');ax.set_ylabel('redundancy $\\mathbb{E}L-H$ (bit per symbol)');ax.legend(loc='upper left')
fig.tight_layout();fs.save(fig,'ch01_more4_gallager',params=dict(seed=3))
