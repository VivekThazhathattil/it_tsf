"""ch32 more3: single hot wire in high-intensity turbulence: bias of mean and rms (Monte Carlo)."""
from figstyle import *
rng=np.random.default_rng(2);N=1_000_000;k=0.2;TIs=np.array([0.05,0.1,0.2,0.3,0.4,0.5,0.6])
bm=[];br=[];neg=[]
for TI in TIs:
    u=TI*rng.standard_normal(N);v=0.8*TI*rng.standard_normal(N);w=0.8*TI*rng.standard_normal(N);Ue=np.sqrt((1+u)**2+v**2+k**2*w**2)
    bm.append(100*(Ue.mean()-1));br.append(100*(Ue.std()/TI-1));neg.append(100*np.mean(1+u<0))
print(np.round(bm,2),np.round(br,2),np.round(neg,2))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].plot(TIs,bm,'k-o',ms=3,label='mean');ax[0].plot(TIs,br,'r--s',ms=3,label='rms');ax[0].plot(TIs,100*0.5*(0.64*(1+k**2))*TIs**2,'b-.',label=r'$\frac{1}{2}(0.64+0.04\cdot0.64)\mathrm{TI}^2$ (mean)')
ax[0].axhline(0,color='gray',lw=0.5);ax[0].set_xlabel(r'turbulence intensity $u_{\rm rms}/U$');ax[0].set_ylabel('error of single-wire result (\\%)');ax[0].legend(fontsize=7)
TI=0.5;u=TI*rng.standard_normal(N);x=np.linspace(-1.2,3.2,400);h,e=np.histogram(1+u,bins=100,range=(-1.2,3.2),density=True);ax[1].plot(0.5*(e[1:]+e[:-1]),h,'k-',label='true $U+u$')
Ue=np.abs(1+u);h2,_=np.histogram(Ue,bins=100,range=(-1.2,3.2),density=True);ax[1].plot(0.5*(e[1:]+e[:-1]),h2,'r--',label='rectified $|U+u|$')
ax[1].axvline(0,color='gray',lw=0.5);ax[1].set_xlabel('velocity $/U$');ax[1].set_ylabel('PDF');ax[1].legend(fontsize=8)
fig.tight_layout();save(fig,'ch32_more3_hw',params=dict(k=k,ratio=0.8))
