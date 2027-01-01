"""S12 Kleinberg navigable small world on an L x L torus: greedy delivery time versus L for exponents r=0,1,2,3."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, networkx as nx, figstyle as fs
rng=np.random.default_rng(5)
def dist(L):
    d=np.arange(L); d=np.minimum(d,L-d); return d[:,None]+d[None,:]
def cdf(L,r):
    D=dist(L).astype(float); w=np.zeros_like(D); w[D>0]=D[D>0]**(-r); w=w.ravel(); c=np.cumsum(w); return c/c[-1]
def greedy(L,C,pairs,r):
    steps=[]
    for (s,t) in pairs:
        x,y=s; tx,ty=t; n=0
        def dd(a,b): 
            dx=abs(a-tx); dy=abs(b-ty); return min(dx,L-dx)+min(dy,L-dy)
        while (x,y)!=(tx,ty):
            k=np.searchsorted(C,rng.random()); cx=(x+k//L)%L; cy=(y+k%L)%L
            best=(dd(cx,cy),cx,cy)
            for ax,ay in ((x+1)%L,y),((x-1)%L,y),(x,(y+1)%L),(x,(y-1)%L):
                v=dd(ax,ay)
                if v<best[0]: best=(v,ax,ay)
            _,x,y=best; n+=1
        steps.append(n)
    return np.mean(steps)
Ls=[16,32,64,128,256,512]; rs=[0,1,2,3]; res={}
fig,ax=fs.plt.subplots(1,2,figsize=(7.4,3.2))
for r,col,mk,ls in zip(rs,'bkrg','sod^',['-.','--','-',':']):
    out=[]
    for L in Ls:
        C=cdf(L,r); npairs=300 if L<=128 else 150
        pairs=[((rng.integers(L),rng.integers(L)),(rng.integers(L),rng.integers(L))) for _ in range(npairs)]
        out.append(greedy(L,C,pairs,r))
    res[r]=out; print(r,np.round(out,1),flush=True)
    ax[0].loglog(Ls,out,mk,color=col,ls=ls,ms=4,label=f'$r={r}$')
ax[0].set_xlabel('lattice side $L$ ($N=L^2$ nodes)'); ax[0].set_ylabel('mean greedy delivery time'); ax[0].legend()
x=np.array(Ls,float)
for r,col,mk,ls in zip(rs,'bkrg','sod^',['-.','--','-',':']): ax[1].semilogx(x,np.array(res[r])/np.log(x)**2,mk,color=col,ls=ls,ms=4)
ax[1].set_xlabel('$L$'); ax[1].set_ylabel('greedy time$\\,/\\,(\\ln L)^2$')
ax[1].set_ylim(0,None)
fs.save(fig,'ch36_gt_klein',params=dict(Ls=Ls,rs=rs))
np.save('../notes/onenote/gt6_klein.npy',np.array([res[r] for r in rs]))
