import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,figstyle as fs,matplotlib.pyplot as plt
rng=np.random.default_rng(11)
U=5.;Ti=1.;dt=0.02;n=2_000_000
Is=np.array([0.05,0.1,0.2,0.3,0.4]);bias=[];bias_c=[];bias_t=[]
for I in Is:
    s=I*U;a=np.exp(-dt/Ti);f=np.empty(n);f[0]=0
    z=rng.standard_normal(n)*np.sqrt(1-a*a)
    from scipy.signal import lfilter
    f=lfilter([1],[1,-a],z);u=U+s*f
    p=np.abs(u)/np.abs(u).max();acc=rng.random(n)<p
    us=u[acc]
    bias.append(us.mean()/u.mean()-1);bias_c.append(np.sum(us/np.abs(us))/np.sum(1/np.abs(us))/u.mean()-1);bias_t.append(I**2)
    print('I=%.2f samples=%d  arithmetic bias %.4f  I^2=%.4f  weighted %.4f'%(I,acc.sum(),bias[-1],I**2,bias_c[-1]))
fig,ax=plt.subplots(figsize=(5,3.3))
ax.plot(Is,bias,'ko',label='arithmetic mean of samples');ax.plot(Is,bias_t,'r--',label=r'$I^2$ (theory)');ax.plot(Is,bias_c,'bs',mfc='none',label=r'weights $1/|u_i|$')
ax.set_xlabel(r'turbulence intensity $I=\sigma/U$');ax.set_ylabel(r'relative bias of the mean $\hat U/U-1$');ax.legend(loc='upper left')
fig.tight_layout();fs.save(fig,'ch13_comp_lda_bias',params=dict(U=U,Ti=Ti,dt=dt,n=n))
