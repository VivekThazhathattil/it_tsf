import os, sys, json, numpy as np
W=os.path.join(os.path.dirname(os.path.abspath(__file__)),'gt11_work');sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
bD=3.0
def roots(b):
    a,bb,c=bD,b-bD,1-b;disc=bb*bb-4*a*c
    return [] if disc<0 else [x for x in [(-bb+s*np.sqrt(disc))/(2*a) for s in (-1,1)] if 0<x<1]
fig,ax=plt.subplots(figsize=(5.2,3.4))
bs=np.linspace(0.3,1.6,600)
hi=[max(roots(b)) if roots(b) else np.nan for b in bs];lo=[min(roots(b)) if (roots(b) and b<1) else np.nan for b in bs]
ax.plot(bs,hi,'k-',label='stable endemic branch');ax.plot(bs,lo,'r--',label='unstable branch (threshold)')
ax.plot([0.3,1],[0,0],'k-');ax.plot([1,1.6],[0,0],'r--')
sim=json.load(open(os.path.join(W,'simpsis.json')))
ax.plot([float(b) for b in sim],[v[0] for v in sim.values()],'bo',ms=5,label=r'simulation, start $\rho_0=0.01$')
ax.plot([float(b) for b in sim],[v[1] for v in sim.values()],'cs',ms=5,label=r'simulation, start $\rho_0=0.8$')
ax.axvline(0.4641,color='g',ls=':');ax.set_xlabel(r'pairwise infectivity $\beta$');ax.set_ylabel(r'endemic fraction $\rho$');ax.legend(fontsize=8,loc='center right',bbox_to_anchor=(1.0,0.38))
fs.save(fig,'ch36_gt_simpcontagion',source_data=['scripts/gt11_work/simpsis.json'],params={'beta_Delta':3.0,'N':3000})
