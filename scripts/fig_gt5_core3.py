import sys,os,math;sys.path.insert(0,os.path.dirname(__file__))
import figstyle as fs,networkx as nx,numpy as np,matplotlib.pyplot as plt
from scipy.optimize import brentq
def core3(c):
    g=lambda z:c*(1-math.exp(-z)*(1+z))-z
    zs=np.linspace(0.05,30,3000);v=[g(z) for z in zs]
    r=[brentq(g,zs[i],zs[i+1]) for i in range(len(zs)-1) if v[i]*v[i+1]<0]
    if not r:return 0.0
    z=max(r);return 1-math.exp(-z)*(1+z+z*z/2)
cs=np.linspace(2.5,6,200);th=[core3(c) for c in cs]
cc=np.array([3.0,3.2,3.4,3.5,3.7,4,4.5,5,5.5,6]);N=20000;sim=[]
for c in cc: sim.append(np.mean([len(nx.k_core(nx.fast_gnp_random_graph(N,c/N,seed=s),3))/N for s in range(4)]))
fig,ax=plt.subplots();ax.plot(cs,th,'k-',label='theory');ax.plot(cc,sim,'ro',mfc='none',label=r'simulation, $N=2\times10^4$')
ax.axvline(3.3509,color='b',ls=':');ax.text(3.37,0.05,r'$c_c=3.351$',color='b')
ax.set_xlabel(r'mean degree $c$');ax.set_ylabel('fraction of nodes in the 3-core');ax.legend(loc='lower right')
fs.save(fig,'ch36_gt_core3',params=dict(N=N,reps=4))
