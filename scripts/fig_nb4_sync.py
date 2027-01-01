"""nb4: transfer entropy vs coupling for unidirectionally coupled maps x->y; sync error."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt, json
mu=1.9; f=lambda x:1-mu*np.abs(x); N=200000; nb=6; rng=np.random.default_rng(1)
def run(eps,N=N,burn=2000):
    x=np.empty(N+burn);y=np.empty(N+burn);x[0]=0.3;y[0]=-0.41
    for n in range(N+burn-1):
        x[n+1]=f(x[n]);y[n+1]=(1-eps)*f(y[n])+eps*f(x[n])
    return x[burn:],y[burn:]
def te(a,b,edges):
    # T_{a->b}=I(b_{n+1};a_n|b_n), common bin edges
    A=np.digitize(a,edges);B=np.digitize(b,edges);B1=B[1:];A0=A[:-1];B0=B[:-1]
    c=np.zeros((nb,nb,nb));np.add.at(c,(B1,A0,B0),1);p=c/c.sum()
    pb0=p.sum((0,1));pb1b0=p.sum(1);pab0=p.sum(0)
    with np.errstate(divide='ignore',invalid='ignore'):
        t=p*np.log2(p*pb0[None,None,:]/(pb1b0[:,None,:]*pab0[None,:,:]))
    return np.nansum(t)
eps_l=np.concatenate([np.linspace(0,0.4,9),np.linspace(0.42,0.56,8),np.linspace(0.6,0.9,4)])
Txy=[];Tyx=[];err=[];Txy_s=[]
for e in eps_l:
    x,y=run(e);edges=np.quantile(x,np.linspace(0,1,nb+1)[1:-1])
    t1=te(x,y,edges);t2=te(y,x,edges);ts=te(rng.permutation(x),y,edges)
    Txy.append(t1);Tyx.append(t2);Txy_s.append(ts);err.append(np.mean(np.abs(x-y)))
    print(f'eps={e:.3f} TE_xy={t1:.4f} TE_yx={t2:.4f} shuffled={ts:.4f} <|x-y|>={err[-1]:.3e}',flush=True)
Txy=np.array(Txy);Tyx=np.array(Tyx);Txy_s=np.array(Txy_s)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].plot(eps_l,Txy-Txy_s,'k-o',ms=3,label=r'$T_{X\to Y}$');ax[0].plot(eps_l,Tyx,'r--s',ms=3,label=r'$T_{Y\to X}$')
ax[0].axvline(1-1/mu,color='b',ls=':',lw=1);ax[0].set_xlabel(r'coupling $\varepsilon$');ax[0].set_ylabel('transfer entropy (bit)');ax[0].legend()
ax[1].semilogy(eps_l,np.maximum(err,1e-17),'k-o',ms=3);ax[1].axvline(1-1/mu,color='b',ls=':',lw=1)
ax[1].set_xlabel(r'coupling $\varepsilon$');ax[1].set_ylabel(r'$\langle|x_n-y_n|\rangle$')
fig.tight_layout();fs.save(fig,'ch23_note_sync',source_data=['simulation fig_nb4_sync.py'],params=dict(mu=mu,N=N,bins=nb))
