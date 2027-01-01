"""nb4: time averages of iid, AR(1) (dependent, ergodic) and non-ergodic processes; Gaussian vs Cauchy sample means; Markov Bernoulli sums."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
rng=np.random.default_rng(5);N=20000;phi=0.95
def ar1(N,R):
    e=rng.standard_normal((R,N))*np.sqrt(1-phi**2);x=np.empty((R,N));x[:,0]=rng.standard_normal(R)
    for n in range(N-1):x[:,n+1]=phi*x[:,n]+e[:,n+1]
    return x
R=300;xi=rng.standard_normal((R,N));xa=ar1(N,R);Z=rng.standard_normal((R,1))+0*xi
cm=lambda x:np.cumsum(x,1)/np.arange(1,N+1)
print('std of time-mean at N=%d: iid %.4f (theory %.4f), AR1 %.4f (theory %.4f), non-ergodic %.3f'%(N,cm(xi)[:,-1].std(),N**-.5,cm(xa)[:,-1].std(),np.sqrt((1+phi)/(1-phi)/N),cm(Z)[:,-1].std()))
cc=rng.standard_cauchy((R,N));gg=rng.standard_normal((R,N))
print('IQR of running mean at N: Cauchy',np.subtract(*np.percentile(cm(cc)[:,-1],[75,25])),'Gauss',np.subtract(*np.percentile(cm(gg)[:,-1],[75,25])))
fig,ax=plt.subplots(1,2,figsize=(7.4,3));n=np.arange(1,N+1)
for i,(x,l,s) in enumerate([(xi,'i.i.d.','k-'),(xa,'AR(1), $\\phi=0.95$','r--'),(Z,'non-ergodic (one random constant)','b-.')]):
    ax[0].semilogx(n,cm(x)[0],s,label=l)
    ax[0].semilogx(n,cm(x)[1],s,lw=0.8)
ax[0].set_xlabel('number of samples $N$');ax[0].set_ylabel('time average $\\frac{1}{N}\\sum X_k$');ax[0].legend(fontsize=7,loc='lower center',bbox_to_anchor=(0.5,1.0),ncol=2)
for i,(x,l,s) in enumerate([(gg,'Gaussian','k-'),(cc,'Cauchy','r--')]):
    ax[1].semilogx(n,cm(x)[0],s,label=l);ax[1].semilogx(n,cm(x)[1],s,lw=0.8)
ax[1].set_ylim(-3,3);ax[1].set_xlabel('number of samples $N$');ax[1].set_ylabel('running mean');ax[1].legend(fontsize=7,loc='lower center',bbox_to_anchor=(0.5,1.0),ncol=2)
fig.tight_layout();fs.save(fig,'ch20_note_timeavg',source_data=['simulation fig_nb4_prob.py'],params=dict(N=N,phi=phi,R=R))
