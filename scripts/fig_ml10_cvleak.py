import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
# values from ml10_calc23.py (rerun here for provenance)
ns={}; src=open('ml10_calc23.py').read(); exec(src,ns)
res,out=ns['res'],ns['out']
fig,(a,b)=plt.subplots(1,2,figsize=(9,3.4),sharey=True)
for ax,d,ttl in ((a,res,'time series'),(b,out,'2D field')):
    keys=list(d); m=[np.mean(d[k]) for k in keys]; s=[np.std(d[k]) for k in keys]; x=np.arange(len(keys))
    ax.bar(x,m,yerr=s,color=['r']+['b']*(len(keys)-1),edgecolor='k',capsize=2); ax.axhline(0,color='k',lw=0.8); ax.set_xticks(x)
    ax.set_xticklabels(['shuffled']+[k.split(', ')[-1].replace('gap ','gap ').replace('buffer ','buf ') for k in keys[1:]],rotation=30,ha='right',fontsize=8)
    ax.text(0.5,0.95,ttl,transform=ax.transAxes,ha='center',va='top')
a.set_ylabel(r'cross-validated $R^2$ (true value $\leq0$)'); a.set_xlabel('time series: block CV with gap (samples)'); b.set_xlabel('2D field: block CV with buffer (cells)')
fs.save(fig,'ch33_ml_cvleak',params=dict(phi=0.995,n=6000,grid=64,ell_cells=5.1))
