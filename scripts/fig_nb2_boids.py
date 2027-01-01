import numpy as np, sys
sys.path.insert(0,'scripts')
import figstyle as fs
import matplotlib.pyplot as plt
N=40; dt=0.1; steps=6000
def run(seed,pert=0.0,rule='boids'):
    r=np.random.default_rng(seed); x=r.uniform(0,10,(N,2)); v=r.normal(0,1,(N,2)); x[0,0]+=pert
    out=[]
    for n in range(steps):
        d=x[None,:,:]-x[:,None,:]; dist=np.linalg.norm(d,axis=2); np.fill_diagonal(dist,1e9)
        near=dist<3.0; close=dist<0.8
        cnt=np.maximum(near.sum(1),1)[:,None]
        coh=(near[:,:,None]*d).sum(1)/cnt          # towards local centre
        ali=(near[:,:,None]*v[None,:,:]).sum(1)/cnt-v*(near.sum(1)>0)[:,None]
        sep=-(close[:,:,None]*d).sum(1)
        a=0.05*coh+0.3*ali+0.5*sep
        v=v+dt*a*3; sp=np.linalg.norm(v,axis=1,keepdims=True); v=v*np.clip(sp,0.5,1.5)/np.maximum(sp,1e-12)
        x=x+dt*v; out.append(x.copy())
    return np.array(out)
A=run(3); B=run(3,1e-9)
sep=np.sqrt(((A-B)**2).sum(2).mean(1)); t=np.arange(1,steps+1)*dt
print('sep at t=',[ (tt,float(sep[int(tt/dt)-1])) for tt in [1,10,30,60,100,200,400,600]])
w=(sep>1e-9)&(sep<1e-2)
i0=np.argmax(sep>1e-8); print('first t>1e-8',t[i0])
sel=(sep>3e-9)&(sep<3e-3); sl=np.polyfit(t[sel],np.log(sep[sel]),1)[0]; print('slope',sl, 'n pts',sel.sum())
# also separate smooth-ish: mean pair
fig,ax=plt.subplots(1,2,figsize=(9.5,3.4))
com=A.mean(1,keepdims=True); R=A-com
for k in range(0,N,4): ax[0].plot(A[:500,k,0],A[:500,k,1],lw=0.5)
ax[0].set_xlabel("$x$"); ax[0].set_ylabel("$y$"); ax[0].set_aspect('equal')
ax[1].semilogy(t,sep,'k'); ax[1].set_xlabel('time $t$'); ax[1].set_ylabel('rms separation $\\delta(t)$')
ax[1].semilogy(t,1e-9*np.exp(sl*t),'r--',label=f'$\\exp({sl:.2f}\\,t)$'); ax[1].set_ylim(1e-10,1e2); ax[1].legend(loc='lower right')
fs.save(fig,'ch23_note_boids',source_data=['simulation 40 boids'],params=dict(N=N,dt=dt,steps=steps))
