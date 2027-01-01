import numpy as np, figstyle as fs
rng=np.random.default_rng(3)
cn=lambda *s:(rng.standard_normal(s)+1j*rng.standard_normal(s))/np.sqrt(2)
fig,ax=fs.plt.subplots(1,2,figsize=(8.6,3.3))
Ms=np.array([1,2,4,8,16,32,64,128,256,512])
for K in []: pass
sd=[np.std(np.sum(abs(cn(20000,M))**2,axis=1)/M) for M in Ms]
ax[0].loglog(Ms,sd,'ko',ms=4,label='simulation'); ax[0].loglog(Ms,1/np.sqrt(Ms),'r--',label=r'$1/\sqrt{M}$')
ax[0].set_xlabel('number of base-station antennas $M$'); ax[0].set_ylabel(r'std of $\|\mathbf{h}\|^2/M$'); ax[0].legend()
K=10; snr=1.0; Mv=np.array([10,12,16,24,32,48,64,100,150,200,300]); zf=[];mr=[]
for M in Mv:
    a=[];b=[]
    for _ in range(300):
        H=cn(K,M)  # K users x M antennas, uplink, equal power per user
        G=H.conj()@H.T   # MRC
        s=np.real(np.diag(G))**2*snr; i=(np.abs(G)**2).sum(1)*snr-s; b.append(np.sum(np.log2(1+s/(i+np.real(np.diag(G))))))
        Gi=np.linalg.inv(H@H.conj().T); a.append(np.sum(np.log2(1+snr/np.real(np.diag(Gi)))))
    zf.append(np.mean(a)); mr.append(np.mean(b))
ax[1].plot(Mv,zf,'r--',label='zero-forcing'); ax[1].plot(Mv,mr,'b-.',label='maximum-ratio'); 
ax[1].set_xlabel('base-station antennas $M$ ($K=10$ users)'); ax[1].set_ylabel('sum rate (bit/s/Hz)'); ax[1].legend()
fs.save(fig,'ch19_massive',params=dict(K=K,snr_per_user=snr,trials=300))
print(np.round(sd,3)); print(np.round(zf,1)); print(np.round(mr,1))
