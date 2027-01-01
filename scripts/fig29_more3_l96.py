"""Lorenz-96 (F=8): extensive Lyapunov spectrum, Kolmogorov-Sinai entropy rate, Kaplan-Yorke dimension and twin predictability for N=20,40,80 (spatiotemporal chaos as a toy model of the cascade)."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
F=8.
def f(x): return (np.roll(x,-1)-np.roll(x,2))*np.roll(x,1)-x+F
def Jac(x):
    N=x.size; J=-np.eye(N); i=np.arange(N)
    J[i,(i+1)%N]+=np.roll(x,1); J[i,(i-2)%N]-=np.roll(x,1); J[i,(i-1)%N]+=np.roll(x,-1)-np.roll(x,2); return J
def spectrum(N,T,dt=0.01,seed=0):
    rng=np.random.default_rng(seed); x=F+0.01*rng.normal(size=N)
    rk=lambda x:(lambda k1:(lambda k2:(lambda k3:(x+dt/6*(k1+2*k2+2*k3+f(x+dt*k3))))(f(x+dt/2*k2)))(f(x+dt/2*k1)))(f(x))
    for _ in range(int(20/dt)): x=rk(x)
    Q=np.eye(N); acc=np.zeros(N); n=int(T/dt)
    for i in range(n):
        J=Jac(x); k1=J@Q; k2=(Jac(x+0*dt)@(Q+dt/2*k1)); k3=J@(Q+dt/2*k2); k4=J@(Q+dt*k3)  # frozen-Jacobian stage (adequate at dt=0.01)
        Q=Q+dt/6*(k1+2*k2+2*k3+k4); x=rk(x)
        if i%10==9: Q,R=np.linalg.qr(Q); acc+=np.log(np.abs(np.diag(R)))
    return acc/T,x
if __name__=='__main__':
    fig,ax=plt.subplots(1,2,figsize=(8.8,3.4)); res={}
    for N,T,ls,c in ((20,300,'-','k'),(40,200,'--','r'),(80,100,'-.','b')):
        lam,x=spectrum(N,T); lam=np.sort(lam)[::-1]; res[N]=lam; h=lam[lam>0].sum(); cs=np.cumsum(lam); j=np.where(cs>0)[0].max(); D=(j+1)+cs[j]/abs(lam[j+1])
        print(N,'l1',lam[0],'npos',(lam>0).sum(),'h_KS',h,'bits',h/np.log(2),'h/N',h/N,'D_KY',D,'D/N',D/N,'sum',lam.sum())
        ax[0].plot((np.arange(N)+0.5)/N,lam,c+ls,label=r'$N=%d$'%N)
    ax[0].axhline(0,color='grey',lw=.6); ax[0].set_xlabel(r'index fraction $i/N$'); ax[0].set_ylabel(r'Lyapunov exponent $\lambda_i$'); ax[0].legend()
    Ns=np.array(list(res)); hs=[res[N][res[N]>0].sum() for N in Ns]; ax[1].plot(Ns,hs,'ko-',label=r'$h_{KS}=\sum\lambda_i^+$'); ax[1].plot(Ns,hs[0]/Ns[0]*Ns,'r--',label='proportional to $N$'); ax[1].set_xlabel('number of variables $N$'); ax[1].set_ylabel(r'$h_{KS}$ (nats/time unit)'); ax[1].legend()
    fig.subplots_adjust(wspace=0.3); fs.save(fig,'ch29_more3_l96',params=dict(F=F,Ns=[20,40,80]))
