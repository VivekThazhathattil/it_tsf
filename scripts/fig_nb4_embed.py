"""nb4: Lorenz delay choice (ACF, AMI), delay portraits; logistic return map; Henon attractor."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
dt=0.01;T=600
sol=solve_ivp(lambda t,s:[10*(s[1]-s[0]),s[0]*(28-s[2])-s[1],s[0]*s[1]-8/3*s[2]],[0,T],[1,1,1],t_eval=np.arange(0,T,dt),rtol=1e-9,atol=1e-11)
x=sol.y[0][2000:];N=len(x)
def acf(x,L):
    x=x-x.mean();return np.array([np.mean(x[:len(x)-k]*x[k:]) for k in range(L)])/x.var()
def ami(x,L,nb=24):
    e=np.quantile(x,np.linspace(0,1,nb+1)[1:-1]);b=np.digitize(x,e);out=[]
    for k in range(L):
        c=np.zeros((nb,nb));np.add.at(c,(b[:len(b)-k],b[k:]),1);p=c/c.sum();pa=p.sum(1);pb=p.sum(0)
        with np.errstate(divide='ignore',invalid='ignore'):out.append(np.nansum(p*np.log2(p/np.outer(pa,pb))))
    return np.array(out)
L=600;a=acf(x,L);m=ami(x,L);lag=np.arange(L)*dt
k1=[k for k in range(25,L-25) if m[k]==m[k-25:k+26].min()][0];kz=(np.where(a<0)[0].tolist() or [L-1])[0]
print('first AMI min at lag',lag[k1],'AMI',m[k1],'ACF first zero at',lag[kz])
fig=plt.figure(figsize=(7.4,5.2));ax=fig.add_subplot(2,2,1)
ax.plot(lag,a,'k-',label='autocorrelation');ax.set_xlabel(r'(a) lag $\tau$');ax.set_ylabel('autocorrelation',color='k')
ax.axhline(0,color='gray',lw=0.5);ax2=ax.twinx();ax2.plot(lag,m,'r--',label='AMI');ax2.set_ylabel('AMI (bit)',color='r');ax2.tick_params(axis='y',colors='r')
ax2.axvline(lag[k1],color='b',ls=':',lw=1);ax.set_title('')
for i,(tau,lab) in enumerate([(0.02,'(b) $\\tau=0.02$ (too small)'),(lag[k1],'(c) $\\tau=%.2f$ (first AMI minimum)'%lag[k1]),(4.0,'(d) $\\tau=4$ (too large)')]):
    k=int(round(tau/dt));ax=fig.add_subplot(2,2,2+i);ax.plot(x[:N-k][:20000],x[k:][:20000],'k-',lw=0.3)
    ax.set_xlabel(r'$x(t)$'+'\n'+lab);ax.set_ylabel(r'$x(t+\tau)$')
fig.tight_layout();fs.save(fig,'ch23_note_delay',source_data=['Lorenz simulation fig_nb4_embed.py'],params=dict(dt=dt,T=T))
# return maps
r=3.9;z=np.empty(3000);z[0]=0.3
for n in range(2999):z[n+1]=r*z[n]*(1-z[n])
h=np.empty((2,20000));h[:,0]=[0.1,0.1]
for n in range(19999):h[:,n+1]=[1-1.4*h[0,n]**2+h[1,n],0.3*h[0,n]]
fig,ax=plt.subplots(1,3,figsize=(7.6,2.7))
ax[0].plot(z[100:-1],z[101:],'k.',ms=2);xx=np.linspace(0,1,200);ax[0].plot(xx,r*xx*(1-xx),'r-',lw=0.8)
ax[0].set_xlabel(r'$x_n$');ax[0].set_ylabel(r'$x_{n+1}$')
t=np.linspace(0,6,400);xs=2*np.exp(-t)
k=40
ax[1].plot(xs[:-k],xs[k:],'k-');ax[1].set_xlabel(r'$x(t)$');ax[1].set_ylabel(r'$x(t+\tau)$')
ax[2].plot(h[0,100:],h[1,100:],'k.',ms=1);ax[2].set_xlabel(r'$u_n$');ax[2].set_ylabel(r'$v_n$')
fig.tight_layout();fs.save(fig,'ch23_note_lowdim',source_data=['analytic maps fig_nb4_embed.py'],params=dict(r=r,henon=(1.4,0.3)))
