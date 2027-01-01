import json, os, sys, numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
W=os.path.join(os.path.dirname(os.path.abspath(__file__)),'gt11_work');d=json.load(open(os.path.join(W,'kleinberg.json')))
fig,ax=plt.subplots(figsize=(5.2,3.4));ls=fs.LS
for i,(L,v) in enumerate(d.items()):
    r=[float(x) for x in v];t=[v[x] for x in v];ax.plot(r,t,color='krbc'[i],ls=ls[i],marker='os^v'[i],ms=4,label=r'$L=%s$ ($n=%d$)'%(L,int(L)**2))
ax.set_yscale('log');ax.set_xlabel(r'long-range exponent $r$');ax.set_ylabel('mean greedy delivery time (hops)');ax.legend()
fs.save(fig,'ch36_gt_kleinberg',source_data=['scripts/gt11_work/kleinberg.json (scripts/gt11_work/s23c.py)'],params={'torus L x L, 1 long-range contact, 200-300 pairs per point'})
