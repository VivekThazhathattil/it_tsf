import numpy as np, figstyle as fs
rng=np.random.default_rng(4)
fig,ax=fs.plt.subplots(1,2,figsize=(8.6,3.4))
P=10.; g1,g2=1.0,0.25   # noise-normalised gains: user 1 strong
a=np.linspace(0,1,201)   # fraction of power to weak user 2 (superposition / DPC)
R1=np.log2(1+g1*(1-a)*P); R2=np.log2(1+g2*a*P/(1+g2*(1-a)*P))
ax[0].plot(R1,R2,'r-',label='superposition / dirty-paper (capacity)')
t=np.linspace(0,1,50); ax[0].plot(t*np.log2(1+g1*P),(1-t)*np.log2(1+g2*P),'b--',label='time sharing')
ax[0].set_xlabel(r'$R_1$ strong user (bit/use)'); ax[0].set_ylabel(r'$R_2$ weak user (bit/use)'); ax[0].legend(loc='upper right')
# MIMO BC: 2 tx antennas, 2 single-antenna users, iid Rayleigh
def trial(P):
    H=(rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)))/np.sqrt(2)
    ps=np.linspace(0,P,201)
    dpc=max(np.linalg.slogdet(np.eye(2)+H.conj().T@np.diag([p,P-p])@H)[1] for p in ps)/np.log(2)
    gains=1/np.real(np.diag(np.linalg.inv(H@H.conj().T)))
    lo,hi=1e-9,1e9
    for _ in range(200):
        nu=np.sqrt(lo*hi); pw=np.clip(nu-1/gains,0,None)
        if pw.sum()>P: hi=nu
        else: lo=nu
    zf=np.sum(np.log2(1+gains*np.clip(nu-1/gains,0,None)))
    tdma=np.log2(1+P*np.max(np.sum(abs(H)**2,axis=1)))
    return dpc,zf,tdma
dB=np.arange(0,31,5); res=np.array([np.mean([trial(10**(d/10)) for _ in range(400)],axis=0) for d in dB])
for j,(l,c,ls) in enumerate([('DPC (capacity)','r','-'),('zero-forcing','b','--'),('TDMA, best user','k',':')]): ax[1].plot(dB,res[:,j],color=c,ls=ls,marker='o',ms=3,label=l)
ax[1].set_xlabel('SNR (dB)'); ax[1].set_ylabel('sum rate (bit/s/Hz)'); ax[1].legend()
fs.save(fig,'ch19_bc',params=dict(P=P,g=[g1,g2],trials=400))
print(np.round(res,2)); print(R1[[0,100,200]],R2[[0,100,200]], np.log2(1+g1*P),np.log2(1+g2*P))
