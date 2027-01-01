"""Entropy of a multiplicative cascade (random p-model): Shannon entropy H_n of the dissipation measure on 2^n cells, information dimension, Renyi/generalised dimensions."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
rng=np.random.default_rng(3)
def cascade(p,n):
    mu=np.array([1.])
    for _ in range(n):
        s=rng.random(mu.size)<0.5; w=np.where(s,p,1-p); mu=np.column_stack([mu*w,mu*(1-w)]).ravel()
    return mu
hb=lambda p:-(p*np.log2(p)+(1-p)*np.log2(1-p))
Dq=lambda p,q:-np.log2(p**q+(1-p)**q)/(q-1)
if __name__=='__main__':
    fig,ax=plt.subplots(1,2,figsize=(8.8,3.4)); n=np.arange(0,15)
    for p,ls,c in ((0.5,'-','k'),(0.6,'--','r'),(0.7,'-.','b'),(0.8,':','c')):
        H=[]; 
        for k in n:
            m=cascade(p,k); H.append(-np.sum(m*np.log2(m)))
        ax[0].plot(n,H,c+ls,marker='o',ms=3,label=r'$p=%.1f$, $h_b=%.3f$'%(p,hb(p)))
        if p==0.7: m=cascade(p,14); print('H14',H[-1],14*hb(p),'KL to uniform',14-H[-1])
    ax[0].set_xlabel(r'cascade level $n$ (cell size $r=L/2^n$)'); ax[0].set_ylabel(r'entropy $H_n$ of the measure (bits)'); ax[0].legend(fontsize=8)
    q=np.linspace(-6,10,161); q=q[np.abs(q-1)>1e-9]
    for p,ls,c in ((0.5,'-','k'),(0.6,'--','r'),(0.7,'-.','b'),(0.8,':','c')): ax[1].plot(q,[Dq(p,x) for x in q],c+ls)
    ax[1].set_xlabel(r'moment order $q$'); ax[1].set_ylabel(r'generalised dimension $D_q$')
    p=0.7; m=cascade(p,14)
    for qq in (0,2,3):
        num=-np.log2(np.sum(m>0)) if qq==0 else -np.log2(np.sum(m**qq))/(qq-1)
        num=(np.log2(np.sum(m>0))/14 if qq==0 else -np.log2(np.sum(m**qq))/((qq-1)*14)); print('q',qq,'numeric D_q',num,'theory',Dq(p,qq))
    print('hb',hb(.7),'mu_int',1+np.log2(.7**2+.3**2),'Dinf',-np.log2(.7),'D-inf',-np.log2(.3))
    fig.subplots_adjust(wspace=0.3); fs.save(fig,'ch29_more3_pmodel',params=dict(ps=[0.5,0.6,0.7,0.8],nmax=14))
