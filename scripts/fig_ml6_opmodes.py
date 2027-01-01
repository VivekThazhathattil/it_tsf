import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
X=np.linspace(0,1,512,endpoint=False);ts=np.linspace(0,1,200);wr=lambda d:(d+.5)%1-.5
def spec(F): s=np.linalg.svd(F,compute_uv=False);return s/s[0]
fig,(a,b)=plt.subplots(1,2,figsize=(9,3.4))
i=0
for w in (0.1,0.02):
    Ft=np.array([np.exp(-wr(X-.25-.5*t)**2/(2*w**2)) for t in ts]).T;Fs=np.array([np.exp(-wr(X-.5)**2/(2*(w*(1+.5*t))**2)) for t in ts]).T
    a.semilogy(spec(Ft)[:60],color='kr'[i],ls=fs.LS[0],label=f'translating, $w={w}$');a.semilogy(spec(Fs)[:60]+1e-17,color='kr'[i],ls=fs.LS[1],label=f'spreading, $w={w}$');i+=1
a.set_ylim(1e-10,2);a.set_xlabel('mode index $k$');a.set_ylabel('$\\sigma_k/\\sigma_1$');a.legend(fontsize=7)
ws=np.array([0.2,0.1,0.07,0.05,0.035,0.02]);nm=[]
for w in ws:
    F=np.array([np.exp(-wr(X-.25-.5*t)**2/(2*w**2)) for t in ts]).T;s=np.linalg.svd(F,compute_uv=False);tail=np.sqrt(np.clip(1-np.cumsum(s**2)/np.sum(s**2),0,None));nm.append(np.argmax(tail<.01)+1)
b.loglog(1/ws,nm,'ko-');b.set_xlabel('$1/w$');b.set_ylabel('modes for $1\\%$ error');print(nm)
fig.subplots_adjust(wspace=0.35);fs.save(fig,'ch34_ml_opmodes',params=dict(n=512,snapshots=200))
