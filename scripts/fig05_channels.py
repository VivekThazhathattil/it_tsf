from figstyle import *
rng=np.random.default_rng(5)
def h(p):
    p=np.clip(p,1e-15,1-1e-15); return -p*np.log2(p)-(1-p)*np.log2(1-p)
# (1) I(X;Y) vs input prob p
p=np.linspace(0,1,401); d=0.2
fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.plot(p,h(p*(1-d)+(1-p)*d)-h(d),'r-',label=r'BSC, $\delta=0.2$')
ax.plot(p,(1-d)*h(p),'b--',label=r'BEC, $\epsilon=0.2$')
ax.plot([.5,.5],[0,1-d],'k:',lw=.8); ax.plot(.5,1-h(d),'ro',ms=4); ax.plot(.5,1-d,'bs',ms=4)
ax.annotate(r'$C_{BEC}=1-\epsilon=0.800$',(.5,.8),(.08,.86),arrowprops=dict(arrowstyle='-',lw=.6),fontsize=9)
ax.annotate(r'$C_{BSC}=1-h(\delta)=0.278$',(.5,.278),(.58,.12),arrowprops=dict(arrowstyle='-',lw=.6),fontsize=9)
ax.set(xlabel=r'$P_X(1)=p$',ylabel=r'$I(X;Y)$ [bits/use]',xlim=(0,1),ylim=(0,1)); ax.legend(loc='upper right',bbox_to_anchor=(1,.75))
ax.set_xticks(np.linspace(0,1,6)); ax.set_xticklabels([f'{t:.1f}' for t in np.linspace(0,1,6)]); ax.set_yticks(np.linspace(0,1,6)); ax.set_yticklabels([f'{t:.1f}' for t in np.linspace(0,1,6)])
save(fig,'ch05_mi_vs_p',params=dict(delta=d,eps=d))
# (2) capacities vs parameter + ARQ simulation
fig,ax=plt.subplots(figsize=(5.2,3.3)); q=np.linspace(0,1,501)
ax.plot(q,1-h(q),'r-',label=r'BSC: $1-h(\delta)$'); ax.plot(q,1-q,'b--',label=r'BEC: $1-\epsilon$')
K=2000; ths=[]; es=np.linspace(0.05,0.95,10)
for e in es:
    uses=sum(rng.geometric(1-e) for _ in range(K)); ths.append(K/uses)
ax.plot(es,ths,'ks',ms=4,mfc='k',label='BEC + feedback (ARQ), Monte Carlo')
ax.axhline(np.log2(5)-1,color='g',ls=':',lw=1); ax.text(0.02,np.log2(5)-1+0.03,r'noisy typewriter (5 letters): $\log_2 5-1=1.32$',fontsize=8,color='g',ha='left')
ax.set(xlabel=r'noise parameter ($\delta$ or $\epsilon$)',ylabel=r'$C$ [bits/use]',xlim=(0,1),ylim=(0,1.5)); ax.legend(loc='upper center',bbox_to_anchor=(.55,.88))
ax.set_xticks(np.linspace(0,1,6)); ax.set_xticklabels([f'{t:.1f}' for t in np.linspace(0,1,6)]); ax.set_yticks([0,.5,1,1.5]); ax.set_yticklabels(['0.0','0.5','1.0','1.5'])
save(fig,'ch05_capacity_curves',params=dict(K=K,seed=5))
# (3) weak converse Pe >= 1 - (C+1/n)/R  for BSC(0.11)
dl=0.11; C=1-h(dl); R=np.linspace(0.05,1.0,500)
fig,ax=plt.subplots(figsize=(5.2,3.3))
for n,ls,c in [(20,'-.','c'),(100,'--','b'),(1000,':','m')]:
    ax.plot(R,np.maximum(0,1-(C+1/n)/R),color=c,ls=ls,label=f'$n={n}$')
ax.plot(R,np.maximum(0,1-C/R),'r-',label=r'$n\to\infty$'); ax.axvline(C,color='k',lw=.7,ls=':'); ax.text(C-.012,.35,r'$C=0.500$',fontsize=9,ha='right')
ax.set(xlabel=r'rate $R=\frac{1}{n}\log M_n$ [bits/use]',ylabel=r'Fano lower bound on $P_e^{(n)}$',xlim=(0,1),ylim=(0,.6)); ax.legend(loc='upper left')
ax.set_xticks(np.linspace(0,1,6)); ax.set_xticklabels([f'{t:.1f}' for t in np.linspace(0,1,6)]); ax.set_yticks(np.linspace(0,.6,7)); ax.set_yticklabels([f'{t:.1f}' for t in np.linspace(0,.6,7)])
save(fig,'ch05_fano_bound',params=dict(delta=dl))
print('C_bsc.11',C)
