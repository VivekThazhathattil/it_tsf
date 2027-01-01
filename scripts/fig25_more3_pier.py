import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
th=np.linspace(0,np.pi,721);cpp=1-4*np.sin(th)**2
def cd(ts,cb):
    t=np.linspace(0,ts,4001);f=np.trapezoid((1-4*np.sin(t)**2)*np.cos(t),t);return f-cb*np.sin(ts)
for n,ts,cb in [('sub',np.radians(80),-1.2),('super',np.radians(120),-0.8)]: print(n,cd(ts,cb))
q=0.5*1000*2.5**2;print('q',q,'Re',2.5*2/1e-6)
for c in (1.2,0.7): print('Cd',c,'F per m',c*q*2,'F 4m',c*q*2*4,'moment',c*q*2*4*2)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.3))
ax[0].plot(np.degrees(th),cpp,'k-',label='potential flow')
for ts,cb,c,ls,l in [(80,-1.2,'r','--','separation at $80^\\circ$'),(120,-0.8,'b','-.','separation at $120^\\circ$')]:
    cp=np.where(th<np.radians(ts),cpp,cb);ax[0].plot(np.degrees(th),cp,c=c,ls=ls,label=l)
ax[0].set_xlabel(r'angle from front stagnation point $\theta$ (deg)');ax[0].set_ylabel(r'$C_p$');ax[0].legend(fontsize=7)
t=np.radians(np.linspace(30,150,200))
for cb,c,ls in [(-0.6,'k','-'),(-0.8,'b','-.'),(-1.2,'r','--'),(-1.5,'m',':')]:
    ax[1].plot(np.degrees(t),[cd(x,cb) for x in t],c=c,ls=ls,label=r'$C_{p,b}=%.1f$'%cb)
ax[1].set_xlabel(r'separation angle $\theta_s$ (deg)');ax[1].set_ylabel(r'$C_D$');ax[1].legend(fontsize=7)
fig.tight_layout()
fs.save(fig,'ch25_more3_pier',params=dict(D=2,U=2.5))
