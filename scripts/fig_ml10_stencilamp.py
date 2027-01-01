import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
ns={}; exec(open('ml10_calc7.py').read().split("width=5")[0],ns)
fit,amp,N,rng=ns['fit'],ns['amp'],ns['N'],ns['rng']
fig,a=plt.subplots(figsize=(5.2,3.4)); k=np.arange(N//2)
for noise,c,ls,lab in ((0,'r','-','trained on exact data'),(1e-1,'b','--','trained with input noise 0.1')):
    w=fit(noise,5,reps=3 if noise>0 else 1); a.plot(k,amp(w)[:N//2],color=c,ls=ls,label=lab)
a.plot(k,np.ones_like(k),'k:',label='exact shift, $|g|=1$'); a.set_xlabel('wavenumber $k$'); a.set_ylabel(r'amplification $|g(k)|$ per step'); a.legend(loc='lower left'); a.set_ylim(0.3,1.1)
fs.save(fig,'ch34_ml_stencilamp',params=dict(N=128,shift_cells=0.37,width=5))
