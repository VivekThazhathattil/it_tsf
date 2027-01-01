"""ch32 more3: POD of a hand-sized 3x4 snapshot matrix: modes and cumulative energy."""
from figstyle import *
X=np.array([[13,3,-5,-11],[4,12,-8,-8],[2,6,-10,2]],float)
U,s,Vt=np.linalg.svd(X);lam=s**2;print(lam,lam/lam.sum(),U,Vt)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1));sensor=np.arange(1,4)
for k,(c,ls,m) in enumerate(zip('krb',['-','--','-.'],'osd')):
    ph=U[:,k]*np.sign(U[0,k]);ax[0].plot(sensor,ph,color=c,ls=ls,marker=m,ms=4,label=r'$\phi_%d$ ($\lambda_%d=%d$)'%(k+1,k+1,round(lam[k])))
ax[0].set_xticks(sensor);ax[0].set_xlabel('sensor index');ax[0].set_ylabel('POD mode component');ax[0].legend(fontsize=8)
ax[1].plot([0,1,2,3],np.r_[0,np.cumsum(lam)/lam.sum()]*100,'k-o',ms=4);ax[1].bar([1,2,3],lam/lam.sum()*100,color='none',edgecolor='r',hatch='//',width=0.4)
ax[1].set_xticks([0,1,2,3]);ax[1].set_xlabel('number of modes retained $r$');ax[1].set_ylabel('energy (%)')
fig.tight_layout();save(fig,'ch32_more3_pod',params=dict(X=X.tolist()))
