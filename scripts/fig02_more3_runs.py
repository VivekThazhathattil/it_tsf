import numpy as np, itertools, math
from scipy.special import gammaln, comb
import figstyle as fs, matplotlib.pyplot as plt
lc=lambda n,k:(gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1))/np.log(2)
h=lambda t:np.where((t>0)&(t<1),-(t*np.log2(np.clip(t,1e-300,1))+(1-t)*np.log2(np.clip(1-t,1e-300,1))),0.)
def N(a,b,r):return comb(a-1,r-1,exact=True)*comb(b+1,r,exact=True) if r>=1 else int(a==0)
n,a=20,8;b=n-a
cnt={}
for pos in itertools.combinations(range(n),a):
    s=np.zeros(n,int);s[list(pos)]=1;r=int(s[0]+np.sum((s[1:]==1)&(s[:-1]==0)));cnt[r]=cnt.get(r,0)+1
print({r:(cnt[r],N(a,b,r)) for r in sorted(cnt)},sum(cnt.values()))
print('r=3',N(a,b,3),math.log2(N(a,b,3)),'C',lc(20,8),'mode r',max(cnt,key=cnt.get))
print('P(r<=3) uniform over class',sum(N(a,b,r) for r in (1,2,3))/comb(20,8,exact=True))
n2,a2=200,60;r2=np.arange(1,61);b2=n2-a2;ex=np.array([math.log2(N(a2,b2,r)) for r in r2]);t=a2/n2;rho=r2/n2
asy=n2*(t*h(rho/t)+(1-t)*h(rho/(1-t)))
print('n=200 peak',r2[ex.argmax()],ex.max(),lc(200,60),'asy at r=20',asy[19],ex[19])
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
rs=np.array(sorted(cnt));ax[0].bar(rs,[cnt[r] for r in rs],color='0.8',edgecolor='k');ax[0].set_xlabel('number of bursts (runs of ones) $r$');ax[0].set_ylabel('number of sequences')
ax[1].plot(r2,ex,'ko',ms=3,label='exact count');ax[1].plot(r2,asy,'r--',label='$n[\\tau h_b(\\rho/\\tau)+(1-\\tau)h_b(\\rho/(1-\\tau))]$');ax[1].axhline(lc(200,60),color='b',ls='-.',label='$\\log_2\\binom{200}{60}$ (i.i.d. class)')
ax[1].set_xlabel('number of bursts $r$');ax[1].set_ylabel('$\\log_2$ number of sequences');ax[1].legend(fontsize=8,loc='lower center')
fig.tight_layout();fs.save(fig,'ch02_more3_runs',params=dict(n=n,a=a,n2=n2,a2=a2))
