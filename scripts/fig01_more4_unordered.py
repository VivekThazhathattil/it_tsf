import numpy as np
from scipy.special import gammaln
import figstyle as fs, matplotlib.pyplot as plt
lg2=lambda x:x/np.log(2)
M=2**20;N=np.unique(np.round(np.logspace(0,5.3,60)).astype(int))
ordd=N*np.log2(M);unord=lg2(gammaln(M+1)-gammaln(N+1)-gammaln(M-N+1));appr=N*np.log2(M/N)+N*np.log2(np.e)
for n in (10,1000,10**4,10**5):
    u=lg2(gammaln(M+1)-gammaln(n+1)-gammaln(M-n+1));print(n,'ordered',n*20,'unordered',u,'saving',n*20-u,'log2 N!',lg2(gammaln(n+1)),'approx',n*np.log2(M/n)+n*np.log2(np.e),'bits/particle',u/n)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].loglog(N,ordd,'k-',label='ordered list, $N\\log_2M$');ax[0].loglog(N,unord,'r--',label='unordered set, $\\log_2 C(M,N)$');ax[0].loglog(N,appr,'b:',label='$N\\log_2(M/N)+N\\log_2\\mathrm{e}$')
ax[0].set_xlabel('number of particles $N$');ax[0].set_ylabel('bits for the whole snapshot');ax[0].legend(fontsize=7.5)
ax[1].semilogx(N,ordd/N,'k-',label='ordered');ax[1].semilogx(N,unord/N,'r--',label='unordered')
ax[1].set_xlabel('number of particles $N$');ax[1].set_ylabel('bits per particle');ax[1].legend()
fig.tight_layout();fs.save(fig,'ch01_more4_unordered',params=dict(M=M))
