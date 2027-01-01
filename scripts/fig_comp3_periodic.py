import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,figstyle as fs,matplotlib.pyplot as plt
from scipy.signal import lfilter
rng=np.random.default_rng(2)
n=400000;Tft=100;phi=0.9
def gen(c):
    e=lfilter([1],[1,-phi],rng.standard_normal(n)*np.sqrt(1-phi**2))  # local, unit-variance wake fluctuation
    p=np.zeros(n)
    for i in range(n):
        p[i]=e[i]+(c*p[i-Tft] if i>=Tft else 0)
    return p/p.std()
def acf(x,L):
    x=x-x.mean();return np.array([np.dot(x[:len(x)-l],x[l:])/np.dot(x,x) for l in range(L)])
def te(src,tgt,lag):
    # linear-Gaussian transfer entropy (nats): I(tgt_t ; src_{t-lag} | tgt_{t-1})
    y=tgt[lag:];y1=tgt[lag-1:-1];xs=src[:len(src)-lag]
    def res(Z,y):
        Z=np.c_[np.ones(len(y)),Z];b=np.linalg.lstsq(Z,y,rcond=None)[0];return np.var(y-Z@b)
    return 0.5*np.log(res(y1[:,None],y)/res(np.c_[y1,xs],y))
res={}
for c in (0.0,0.3):
    p=gen(c);res[c]=(acf(p,320),p)
    print('c=%.1f  rho(Tft)=%.3f rho(2Tft)=%.3f rho(50)=%.3f'%(c,res[c][0][Tft],res[c][0][2*Tft],res[c][0][50]))
    for lag in (Tft-3,Tft,Tft+3,2*Tft):
        print('   TE(p(t-lag)->p(t)|p(t-1)) lag=%d: %.5f nats'%(lag,te(p,p,lag)))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
lg=np.arange(320)
for c,col,ls in ((0.0,'k','-'),(0.3,'r','--')): ax[0].plot(lg,res[c][0],color=col,ls=ls,label=('no contamination' if c==0 else r'periodic wrap, echo $c=0.3$'))
ax[0].axvline(Tft,color='b',ls=':',lw=0.8);ax[0].set_xlabel(r'lag $\tau$ (time steps; flow-through time 100)');ax[0].set_ylabel('probe autocorrelation');ax[0].legend(fontsize=8)
lags=np.arange(20,260,4)
for c,col,ls in ((0.0,'k','-'),(0.3,'r','--')): ax[1].plot(lags,[te(res[c][1],res[c][1],l) for l in lags],color=col,ls=ls)
ax[1].set_xlabel(r'lag $\tau$ (time steps)');ax[1].set_ylabel(r'$T(\tau)$ (nats)');ax[1].axvline(Tft,color='b',ls=':',lw=0.8)
fig.tight_layout();fs.save(fig,'ch13_comp_periodic_echo',params=dict(n=n,Tft=Tft,phi=phi))
