import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, numpy as np
import matplotlib.pyplot as plt
N=2000; u=(np.arange(N)+0.5)/N; rng=np.random.default_rng(1)
dists={'Lorentzian ($\\gamma=0.5$)':0.5*np.tan(np.pi*(u-0.5)),'uniform on $[-1,1]$':2*u-1}
def sweep(w,Ks,dt=0.05,T=150):
    th=rng.uniform(-np.pi,np.pi,N); out=[]
    def f(th):
        z=np.exp(1j*th).mean(); return w+np.imag(z*np.exp(-1j*th))*K*1.0  # K r sin(psi-th)
    for K in Ks:
        rs=[]
        for s in range(int(T/dt)):
            k1=f(th);k2=f(th+dt/2*k1);k3=f(th+dt/2*k2);k4=f(th+dt*k3); th=th+dt/6*(k1+2*k2+2*k3+k4)
            if s>int(T/dt)*0.5: rs.append(abs(np.exp(1j*th).mean()))
        out.append(np.mean(rs))
    return np.array(out)
Ks=np.linspace(0.2,2.4,23); fig,ax=plt.subplots(figsize=(5.2,3.4)); res={}
for i,(nm,w) in enumerate(dists.items()):
    up=sweep(w,Ks); ax.plot(Ks,up,color='kr'[i],marker='os'[i],ls='none',ms=3.5,label=nm+' up-sweep'); res[nm]=up
    if i==1: dn=sweep(w,Ks[::-1]); ax.plot(Ks[::-1],dn,color='b',marker='^',ls='none',ms=3.5,label='uniform, down-sweep'); res['dn']=dn
Kl=np.linspace(1,2.4,100); ax.plot(Kl,np.sqrt(1-1/Kl),'k-',lw=1,label=r'$\sqrt{1-K_c/K}$, $K_c=1$')
ax.axvline(4/np.pi,color='r',ls='--',lw=0.9); ax.axhline(np.pi/4,color='r',ls=':',lw=0.9)
ax.set_xlabel('coupling $K$'); ax.set_ylabel('order parameter $r$'); ax.legend(loc='lower center',bbox_to_anchor=(0.5,1.0),ncol=2,fontsize=7.5); fig.tight_layout()
fs.save(fig,'ch36_gt_kuramoto',source_data=['simulation: all-to-all Kuramoto, N=2000, RK4 dt=0.05'],params=dict(N=N,dt=0.05,T=150))
for k,v in res.items(): print(k,np.round(v,3))
print(np.round(Ks,2))
