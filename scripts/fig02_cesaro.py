from figstyle import *
k=np.arange(1,61); 
fig,ax=plt.subplots(1,2,figsize=(7,2.9))
a=1/k; c=np.cumsum(a)/k
ax[0].plot(k,a,'k-o',ms=3,label='$a_k=1/k$'); ax[0].plot(k,c,'r--s',ms=3,label='Ces\\`aro mean $c_n$'); ax[0].axhline(0,color='b',ls=':',lw=1)
ax[0].set_xlabel('$k$ or $n$'); ax[0].set_ylabel('value'); ax[0].legend(); ax[0].text(0.55,0.5,'limit $L=0$',transform=ax[0].transAxes,color='b')
a=(-1.0)**(k+1); c=np.cumsum(a)/k
ax[1].plot(k,a,'k-o',ms=3,label='$a_k=(-1)^{k+1}$'); ax[1].plot(k,c,'r--s',ms=3,label='Ces\\`aro mean $c_n$'); ax[1].axhline(0,color='b',ls=':',lw=1)
ax[1].set_xlabel('$k$ or $n$'); ax[1].set_ylabel('value'); ax[1].legend(loc='center right',bbox_to_anchor=(1,0.6)); ax[1].set_ylim(-1.3,1.5)
fig.tight_layout(); save(fig,'ch02_cesaro'); print(c[[0,1,2,3,59]], (np.cumsum(1/k)/k)[[9,59]])
