import numpy as np, pickle, figstyle as fs, os
import matplotlib.pyplot as plt
R=pickle.load(open(os.path.join(fs.ROOT,'notes','onenote','ml10_pinn.pkl'),'rb'))
fig,(a,b)=plt.subplots(1,2,figsize=(9,3.4),sharey=True)
for ax,sw in ((a,1.0),(b,8.0)):
    h=R[(sw,0)]; ax.semilogy(h[:,0],np.maximum(h[:,2],1e-4),'k-',label=r'mode $k=1$ (amplitude 1)'); ax.semilogy(h[:,0],np.maximum(h[:,3],1e-4),'r--',label=r'mode $k=8$ (amplitude 0.5)')
    ax.semilogy(h[:,0],np.maximum(h[:,4],1e-4),'b-.',label='total relative $L^2$ error'); ax.set_xlabel('Adam iteration'); ax.set_xlim(0,3000); ax.axhline(0.1,color='g',ls=':',lw=1)
a.set_ylabel('relative error'); a.legend(loc='lower left'); a.text(0.97,0.95,'initial weight scale 1',transform=a.transAxes,ha='right',va='top'); b.text(0.97,0.95,'initial weight scale 8',transform=b.transAxes,ha='right',va='top')
fs.save(fig,'ch34_ml_pinnbias',source_data=['notes/onenote/ml10_pinn.pkl'],params=dict(m=100,lr=3e-3,lam_bc=10))
