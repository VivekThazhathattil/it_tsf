"""ch31 more3: coarse-grained Shannon entropy of a stirred blob under the baker's map, three observation grids."""
from figstyle import *
rng=np.random.default_rng(5);Np=400000
def baker(x,y):
    k=np.floor(2*x);return 2*x-k,(y+k)/2
x0=rng.random(Np)/16;y0=rng.random(Np)/16;n=np.arange(0,17)
def Sg(x,y,g):
    c=2**g;ix=np.minimum((x*c).astype(int),c-1);iy=np.minimum((y*c).astype(int),c-1);p=np.bincount(ix*c+iy,minlength=c*c)/len(x);p=p[p>0];return -np.sum(p*np.log2(p))
res={g:[] for g in (4,6,8)};x,y=x0.copy(),y0.copy()
for it in n:
    for g in res: res[g].append(Sg(x,y,g))
    x,y=baker(x,y)
for g in res: print(g,np.round(res[g],2))
# with weak diffusion: Gaussian noise of std s after each map, tracked with the 64x64 grid
x,y=x0.copy(),y0.copy();sd=2e-3;rd=[]
for it in n:
    rd.append(Sg(x,y,6));x,y=baker(x,y);x=(x+sd*rng.standard_normal(Np))%1;y=(y+sd*rng.standard_normal(Np))%1
print('diff',np.round(rd,2))
fig,ax=plt.subplots(figsize=(5.2,3.3))
for (g,c,ls) in zip(res,'krb',['-','--','-.']):
    ax.plot(n,res[g],color=c,ls=ls,marker='o',ms=3,label=r'grid $%d\times%d$ ($\max=%d$ bits)'%(2**g,2**g,2*g))
ax.plot(n,rd,'g:',marker='s',ms=3,label=r'grid $64\times64$, with diffusion')
ax.plot(n[:9],4+n[:9],color='c',ls=':',lw=0.8,label='slope 1 bit per iteration');ax.set_xlabel('map iterations $n$ (stirring time)');ax.set_ylabel('coarse-grained entropy (bits)');ax.legend(fontsize=7,loc='lower right')
fig.tight_layout();save(fig,'ch31_more3_baker',params=dict(N=Np,blob=1/16,diff=sd))
