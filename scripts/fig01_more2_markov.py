from figstyle import *
def h(p): return -(p*np.log2(p)+(1-p)*np.log2(1-p))
a,b=0.05,0.15; pi1=a/(a+b); pi0=1-pi1; rate=pi0*h(a)+pi1*h(b); H1=h(pi1); print('pi1',pi1,'H1',H1,'rate',rate)
ns=np.arange(1,17)
# hidden Markov: Y=X flipped w.p. e
e=0.05; T=np.array([[1-a,a],[b,1-b]]); Em=np.array([[1-e,e],[e,1-e]])
joint=np.array([[pi0*Em[0,0],pi0*Em[0,1]],[pi1*Em[1,0],pi1*Em[1,1]]]) # state x symbol y; array over sequences: alpha[seq,state]
alpha=np.array([[pi0*Em[0,0],pi1*Em[1,0]],[pi0*Em[0,1],pi1*Em[1,1]]])  # seq index = y1 ; alpha[y1,x1]
HY=[]
for n in ns:
    P=alpha.sum(1); HY.append(-(P*np.log2(P)).sum())
    if n<ns[-1]:
        new=np.zeros((alpha.shape[0]*2,2))
        for y in (0,1):
            new[y::2]=(alpha@T)*Em[:,y][None,:]   # index = seq*2+y
        alpha=new
HY=np.array(HY); cond=np.diff(np.concatenate([[0],HY]))
rateHMM=cond[-1]; print('cond',cond[[0,1,3,7,15]],'HYn/n',(HY/ns)[[0,1,3,7,15]])
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].plot(ns,H1+(ns-1)*rate,'k',alpha=0)  # placeholder
ax[0].plot(ns,(H1+(ns-1)*rate)/ns,'k-o',ms=3,label=r'$H(X^n)/n$'); ax[0].plot(ns[1:],[rate]*(len(ns)-1),'r--s',ms=3,label=r'$H(X_n|X^{n-1})$'); ax[0].axhline(H1,color='b',ls=':',label=r'$H(X_1)$ (i.i.d. model)')
ax[0].set_ylim(0.3,0.9); ax[0].set_xlabel(r'block length $n$'); ax[0].set_ylabel('bits per symbol'); ax[0].legend(fontsize=7.5)
ax[1].plot(ns,HY/ns,'k-o',ms=3,label=r'$H(Y^n)/n$'); ax[1].plot(ns,cond,'r--s',ms=3,label=r'$H(Y_n|Y^{n-1})$'); ax[1].axhline(rateHMM,color='b',ls=':',label=r'limit (value at $n=16$)')
ax[1].set_xlabel(r'block length $n$'); ax[1].set_ylabel('bits per symbol'); ax[1].legend(fontsize=7.5)
fig.tight_layout(); save(fig,'ch01_more2_markov',params=dict(a=a,b=b,e=e))
