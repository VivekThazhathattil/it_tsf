"""ch04 jq: density evolution of a (3,6) LDPC code on the BEC."""
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
eps_list=[0.40,0.42,0.43,0.44]
for e,ls,c in zip(eps_list,fs.LS,'krbc'):
    x=e;tr=[x]
    for _ in range(80):x=e*(1-(1-x)**5)**2;tr.append(x)
    ax[0].plot(tr,ls=ls,color=c,label=r'$\epsilon=%.2f$'%e)
ax[0].set_yscale('log');ax[0].set_ylim(1e-8,1);ax[0].set_xlabel('iteration $\\ell$');ax[0].set_ylabel(r'message erasure probability $x_\ell$');ax[0].legend(loc='lower right')
xx=np.linspace(0,0.5,400)
for e,ls,c in zip(eps_list,fs.LS,'krbc'):ax[1].plot(xx,e*(1-(1-xx)**5)**2,ls=ls,color=c)
ax[1].plot(xx,xx,color='g',ls=(0,(1,1)));ax[1].set_xlabel(r'$x$');ax[1].set_ylabel(r'$f_\epsilon(x)$')
fig.tight_layout();print(fs.save(fig,'ch04_jq_ldpc',params=dict(dv=3,dc=6,eps=eps_list),source_data=['analytic density-evolution recursion']))
