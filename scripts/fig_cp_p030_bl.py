import sys,os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from scipy.integrate import solve_bvp
fig,ax=plt=None,None
import matplotlib.pyplot as plt
fig,ax=plt.subplots()
x=np.linspace(0,1,4001)
ax.plot(x,2*x+1,color='0.6',ls=':',label=r'outer $2x+1$')
for k,eps in enumerate([0.1,0.01]):
    fun=lambda x,Y:np.vstack([Y[1],((2*x+1)*Y[1]-2*Y[0])/eps])
    bc=lambda a,b:np.array([a[0]-1,b[0]])
    s=solve_bvp(fun,bc,x,np.vstack([1-x,-np.ones_like(x)]),tol=1e-8,max_nodes=400000)
    ax.plot(x,s.sol(x)[0],color=['r','b'][k],ls=fs.LS[k],label=r'numerical, $\varepsilon=%g$'%eps)
    ax.plot(x[::200],(2*x+1-3*np.exp(-3*(1-x)/eps))[::200],'o',color=['r','b'][k],ms=3,mfc='none',label=r'composite, $\varepsilon=%g$'%eps)
ax.set_xlabel(r'$x$');ax.set_ylabel(r'$y$');ax.set_ylim(-0.1,3.3);ax.legend(loc='upper left')
fs.save(fig,'ch39_cp_bl',source_data=['numerical BVP (scipy solve_bvp)'],params=dict(eps=[0.1,0.01],alpha=1,beta=0))
