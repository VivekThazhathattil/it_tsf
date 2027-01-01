import numpy as np, figstyle as fs, importlib.util, sys
import matplotlib.pyplot as plt
src=open('ml10_calc4.py').read().split("u=np.array([1.,1.,1.])")[0]; ns={}; exec(src,ns)
step,run=ns['step'],ns['run']; dt=ns['dt']
u=np.array([1.,1.,1.])
for i in range(2000): u=step(u,28.,dt)
Ts=np.arange(1,31); g=[abs(run(u,28.,T,du0=[1,0,0])[1][0]) for T in Ts]
def fd(T,e):
    return abs((run(u+[e,0,0],28.,T)[0][0]-run(u-[e,0,0],28.,T)[0][0])/(2*e))
fig,a=plt.subplots(figsize=(5.2,3.4))
a.semilogy(Ts,g,'k-',label='forward-mode AD (exact tangent)')
for e,c,ls in ((1e-4,'r','--'),(1e-7,'b','-.'),(1e-10,'c',':')): a.semilogy(Ts[::2],[fd(T,e) for T in Ts[::2]],c+ls[0:1] if False else c,ls=ls,marker='o',ms=3,label='central difference, $h=10^{%d}$'%np.log10(e))
a.semilogy(Ts,np.exp(0.9*Ts)*1.5,color='g',ls=(0,(1,1)),label=r'$\mathrm{e}^{0.9\,T}$ (Lyapunov exponent $\approx0.9$)'); a.set_xlabel('integration time $T$'); a.set_ylabel(r'$|\partial x(T)/\partial x_0|$'); a.legend(loc='upper left',fontsize=8); a.set_ylim(1e-1,1e12)
fs.save(fig,'ch34_ml_lorenzgrad',params=dict(sigma=10,rho=28,beta=8/3,dt=0.01))
