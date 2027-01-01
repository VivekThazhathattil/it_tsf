import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np, itertools, datetime
plt.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm'})
hb=lambda p: 0. if p<=0 or p>=1 else -p*np.log2(p)-(1-p)*np.log2(1-p)
a,N=0.2,12
Pm=np.array([[1-a,a],[a,1-a]]); pi=np.array([.5,.5])
def rate(e):
    B=np.array([[1-e,e],[e,1-e]]); Hn=[0]
    for n in (N-1,N):
        s=0
        for y in itertools.product([0,1],repeat=n):
            al=pi*B[:,y[0]]
            for k in range(1,n): al=(al@Pm)*B[:,y[k]]
            p=al.sum(); s-=p*np.log2(p) if p>0 else 0
        Hn.append(s)
    return Hn[2]-Hn[1]
eps=np.linspace(0,.5,26); r=np.array([rate(e) for e in eps])
Hx=hb(a); up=np.minimum(1,Hx+np.array([hb(e) for e in eps]))
fig,ax=plt.subplots(figsize=(5.5,3.6))
ax.plot(eps,r,'k-',label=r'$\bar H(Y)$ (exact, $n=12$)')
ax.plot(eps,up,'r--',label=r'upper bound $\min\{1,\bar H(X)+h_b(\epsilon)\}$')
ax.axhline(Hx,color='b',ls=':',label=r'lower bound $\bar H(X)=h_b(0.2)$')
ax.axhline(1,color='c',ls='-.',lw=.8,label='$1$ bit (binary maximum)')
ax.set_xlabel(r'noise level $\epsilon$ (crossover probability)');ax.set_ylabel('entropy rate (bit/symbol)')
ax.set_xticks([0,.1,.2,.3,.4,.5]);ax.set_yticks([0.7219,0.8,0.9,1.0]);ax.set_yticklabels(['0.722','0.8','0.9','1.0']);ax.set_ylim(0.68,1.04)
ax.legend(fontsize=7.5,loc='center right',bbox_to_anchor=(1,0.42),frameon=False)
fig.tight_layout()
fig.savefig('figures/ch02_hmm_noise.pdf',metadata={'Title':'HMM entropy rate vs observation noise','Subject':'script: scripts/fig_audit_ch02_hmm_noise.py; created '+datetime.datetime.now().isoformat()+'; params: flip prob 0.2, BSC crossover eps in [0,0.5], exact enumeration n=12','Creator':'matplotlib'})
