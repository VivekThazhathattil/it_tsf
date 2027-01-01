import numpy as np, networkx as nx
from ph import *
def cloud2():
    r=np.random.default_rng(4);t1=2*np.pi*np.arange(14)/14+0.02*r.standard_normal(14);t2=2*np.pi*np.arange(10)/10+0.02*r.standard_normal(10)
    return np.vstack([np.c_[np.cos(t1),np.sin(t1)]+0.02*r.standard_normal((14,2)),np.c_[3+0.5*np.cos(t2),0.5*np.sin(t2)]+0.02*r.standard_normal((10,2))])
P=cloud2();np.save('ph_cloud.npy',P);bars,D=rips_persistence(P)
mst=sorted(d['weight'] for _,_,d in nx.minimum_spanning_tree(nx.from_numpy_array(D)).edges(data=True))
print('n',len(P),'H0 finite',len([1 for b,d in bars[0] if np.isfinite(d)]),'infinite',sum(np.isinf(d) for b,d in bars[0]),'equals MST',np.allclose(sorted(d for b,d in bars[0] if np.isfinite(d)),mst),'largest MST edge',mst[-1],'2nd',mst[-2])
H1=sorted(bars[1],key=lambda x:-(x[1]-x[0]));print('H1',[(round(b,3),round(d,3),round(d-b,3)) for b,d in H1[:5]],len(H1))
print('theory births 2sin(pi/14)',2*np.sin(np.pi/14),'2*0.5*sin(pi/10)',np.sin(np.pi/10))
for eps in (0.3,0.5,1.0,1.4,2.0,2.5):
    print(eps,betti_direct(P,eps),(sum(1 for b,d in bars[0] if b<=eps<d),sum(1 for b,d in bars[1] if b<=eps<d)))
import json;json.dump({'H0':[(float(b),None if np.isinf(d) else float(d)) for b,d in bars[0]],'H1':[(float(b),float(d)) for b,d in bars[1]]},open('ph_bars.json','w'))
