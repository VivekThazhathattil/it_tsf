import numpy as np, figstyle as fs, matplotlib.pyplot as plt
rng=np.random.default_rng(1)
h=lambda x:-x*np.log2(x)-(1-x)*np.log2(1-x)
def make_H(n,dv=3,dc=6):
    m=n*dv//dc; sock_v=np.repeat(np.arange(n),dv); sock_c=np.repeat(np.arange(m),dc); rng.shuffle(sock_c)
    return sock_v,sock_c,m
def decode(sv,sc,n,m,s,y,p,it=60):
    E=len(sv); L0=(1-2*y)*np.log((1-p)/p); sgn=1-2*s[sc]   # check parity sign
    mv=L0[sv].copy()
    for _ in range(it):
        t=np.tanh(np.clip(mv,-30,30)/2)
        # product over edges at each check, excluding self
        lt=np.log(np.abs(t)+1e-300); sg=np.sign(t)+(t==0)
        S=np.bincount(sc,lt,m); Sg=np.ones(m)
        neg=np.bincount(sc,(sg<0).astype(float),m)%2; Sg=1-2*neg
        prod=Sg[sc]*sg*np.exp(S[sc]-lt)*sgn
        mc=2*np.arctanh(np.clip(prod,-1+1e-12,1-1e-12))
        tot=L0+np.bincount(sv,mc,n)
        mv=tot[sv]-mc
        xh=(tot<0).astype(int)
        if np.all(np.bincount(sc,xh[sv],m)%2==s): break
    return xh
def run(n,ps,frames):
    sv,sc,m=make_H(n); out=[]
    for p in ps:
        errs=0;fe=0
        for _ in range(frames):
            x=rng.integers(0,2,n); z=(rng.random(n)<p).astype(int); y=x^z
            s=np.bincount(sc,x[sv],m)%2
            xh=decode(sv,sc,n,m,s,y,p); e=(xh!=x).sum(); errs+=e; fe+=e>0
        out.append((errs/(n*frames),fe/frames)); print(n,p,out[-1],flush=True)
    return out
ps=np.array([0.03,0.045,0.06,0.07,0.08,0.09,0.10])
fig,ax=plt.subplots()
for n,ls,c in [(500,'-','k'),(2000,'--','r'),(8000,'-.','b')]:
    r=run(n,ps,60 if n<8000 else 20); ax.semilogy(ps,[max(a[1],1e-3) for a in r],ls=ls,color=c,marker='o',ms=3,label=r'block length $n=%d$'%n)
ax.axvline(0.11,color='g',ls=':',label=r'Slepian--Wolf limit $h(p)=\frac{1}{2}$, $p=0.110$')
ax.set_xlabel('crossover probability $p$ of the correlation channel');ax.set_ylabel('frame error rate');ax.legend(fontsize=8)
fs.save(fig,'ch17_ldpc_fer',params=dict(dv=3,dc=6,rate=0.5,iters=60))
