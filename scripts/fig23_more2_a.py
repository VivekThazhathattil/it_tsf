import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt
from scipy import linalg
rng=np.random.default_rng(23);L2=np.log(2)
def ar_filter(b,a,e): 
    from scipy.signal import lfilter; return lfilter(b,a,e)
def te_bits(y,x,k,u,kx=1):
    # TE x->y: y_{t+1} | y_t..y_{t-k+1} ; source x_{t+1-u}..(kx values)
    T=len(y);m=max(k,u+kx)+1;t=np.arange(m,T)
    Y=y[t];Yp=np.stack([y[t-j] for j in range(1,k+1)],1);Xs=np.stack([x[t-u-j+1] for j in range(1,kx+1)],1) if False else np.stack([x[t-u+1-j] for j in range(kx)],1)
    def rv(A): 
        b=np.linalg.lstsq(A,Y,rcond=None)[0];return np.var(Y-A@b)
    return 0.5*np.log2(rv(Yp)/rv(np.hstack([Yp,Xs])))
# A: corr vs MI vs TE
N=400000;a,bb,c,d=0.9,0.5,0.4,3
ex=rng.standard_normal(N);ey=rng.standard_normal(N);x=np.zeros(N);y=np.zeros(N)
from scipy.signal import lfilter
x=lfilter([1],[1,-a],ex)
y=np.zeros(N)
for t in range(d,N): pass
# y_t=b y_{t-1}+c x_{t-3}+ey: filter x delayed
xd=np.concatenate([np.zeros(d),x[:-d]]);y=lfilter([1],[1,-bb],c*xd+ey)
lags=np.arange(-12,13);rho=[]
for l in lags:
    if l>=0: rho.append(np.corrcoef(x[:N-l],y[l:])[0,1])
    else: rho.append(np.corrcoef(x[-l:],y[:N+l])[0,1])
rho=np.array(rho);MI=-0.5*np.log2(1-rho**2)
us=np.arange(1,9);txy=[te_bits(y,x,3,u,1) for u in us];tyx=[te_bits(x,y,3,u,1) for u in us]
fig,ax=plt.subplots(1,2,figsize=(8.4,3.4))
ax[0].plot(lags,rho,'k-o',ms=3,label='correlation $\\rho_{xy}(\\tau)$');ax[0].plot(lags,MI,'r--s',ms=3,label='mutual information (bit)')
ax[0].set_xlabel('lag $\\tau$ ($y$ delayed by $\\tau$ relative to $x$)');ax[0].set_ylabel('$\\rho$ or $I$ (bit)');ax[0].legend(fontsize=8,loc='upper left')
ax[1].plot(us-1,txy,'k-o',ms=3,label='$T_{X\\to Y}$');ax[1].plot(us-1,tyx,'r--s',ms=3,label='$T_{Y\\to X}$');ax[1].set_xlabel('delay of the source sample (samples)');ax[1].set_ylabel('transfer entropy (bit)');ax[1].legend(fontsize=8)
fig.tight_layout()
fs.save(fig,'ch23_more2_te_vs_corr',params=dict(a=a,b=bb,c=c,delay=d,N=N))
print('rho lags',dict(zip(lags,np.round(rho,3))));print('MI max',MI.max(),'TE xy',np.round(txy,4),'TE yx',np.round(tyx,5))
# B spurious TE from common driver
z=lfilter([1],[1,-0.9],rng.standard_normal(N))
def sh(s,k): return np.concatenate([np.zeros(k),s[:-k]])
x2=sh(z,1)+0.5*rng.standard_normal(N);y2=sh(z,3)+0.5*rng.standard_normal(N)
ks=np.arange(1,9);t1=[te_bits(y2,x2,k,1,1) for k in ks];t2=[te_bits(x2,y2,k,1,1) for k in ks]
def te_cond(y,x,zz,k):
    T=len(y);m=k+3;t=np.arange(m,T);Y=y[t];Yp=np.stack([y[t-j] for j in range(1,k+1)],1);Xs=x[t][:,None];Z=np.stack([zz[t-j] for j in range(0,6)],1)
    def rv(A): b=np.linalg.lstsq(A,Y,rcond=None)[0];return np.var(Y-A@b)
    return 0.5*np.log2(rv(np.hstack([Yp,Z]))/rv(np.hstack([Yp,Z,Xs])))
t3=[te_cond(y2,x2,z,k) for k in ks]
fig,ax=plt.subplots(figsize=(5.2,3.4))
ax.plot(ks,t1,'k-o',ms=3,label='$T_{X\\to Y}$ (no coupling!)');ax.plot(ks,t2,'r--s',ms=3,label='$T_{Y\\to X}$');ax.plot(ks,t3,'b-.^',ms=3,label='$T_{X\\to Y}$ given the driver $Z$')
ax.set_xlabel('history length $k$ of $Y$');ax.set_ylabel('transfer entropy (bit)');ax.legend(fontsize=8);ax.set_ylim(-0.005,0.2)
fig.tight_layout()
fs.save(fig,'ch23_more2_te_hidden',params=dict(N=N))
print('hidden TE xy',np.round(t1,4),'yx',np.round(t2,4),'cond',np.round(t3,5))
# C Kolmogorov-Szego
M=2**16;w=2*np.pi*np.arange(M)/M;w=np.where(w>np.pi,w-2*np.pi,w)
def pred(S,ps):
    r=np.fft.ifft(S).real;out=[]
    for p in ps:
        if p==0: out.append(r[0]);continue
        Tm=linalg.toeplitz(r[:p]);ph=np.linalg.solve(Tm,r[1:p+1]);out.append(r[0]-ph@r[1:p+1])
    return np.array(out)/r[0],r
S1=1/np.abs(1-0.9*np.exp(-1j*w))**2
S2=(w**2+0.05**2)**(-5/6)
ps=np.arange(0,31)
E1,r1=pred(S1,ps);E2,r2=pred(S2,ps)
fl1=np.exp(np.mean(np.log(S1)))/np.mean(S1);fl2=np.exp(np.mean(np.log(S2)))/np.mean(S2)
fig,ax=plt.subplots(1,2,figsize=(8.4,3.4))
o=np.argsort(w);ax[0].loglog(np.abs(w[o][w[o]>0]),S1[o][w[o]>0]/S1.mean(),'k-',label='AR(1), $a=0.9$');ax[0].loglog(np.abs(w[o][w[o]>0]),S2[o][w[o]>0]/S2.mean(),'r--',label='$(\\omega^2+\\omega_0^2)^{-5/6}$, $\\omega_0=0.05$')
ax[0].set_xlabel('angular frequency $\\omega$ (rad per sample)');ax[0].set_ylabel('spectrum $S(\\omega)/\\sigma^2$');ax[0].legend(fontsize=8,loc='lower left')
ax[1].semilogy(ps,E1,'k-o',ms=3,label='AR(1) spectrum');ax[1].axhline(fl1,color='k',ls=':');ax[1].semilogy(ps,E2,'r--s',ms=3,label='$-5/3$ spectrum');ax[1].axhline(fl2,color='r',ls=':')
ax[1].set_xlabel('order $p$ of the linear predictor');ax[1].set_ylabel('prediction error $/\\sigma^2$');ax[1].set_ylim(0.14,1.3);ax[1].legend(fontsize=8,loc='center right')
fig.tight_layout()
fs.save(fig,'ch23_more2_szego',params=dict(M=M))
print('flatness AR1',fl1,1-0.81,'pred1',E1[:4],'flat2',fl2,'E2',E2[[0,1,2,5,10,30]],'info rate bits',-0.5*np.log2(fl1),-0.5*np.log2(fl2))
# D predictive information OU
lt=np.linspace(0,4,401);s0=0.1;x0=2.0
sf2=(1-np.exp(-2*lt))+s0**2*np.exp(-2*lt);m=x0*np.exp(-lt)
disp=0.5*(-np.log(sf2)+sf2-1)/L2;sig=0.5*m**2/L2
R=disp+sig
fig,ax=plt.subplots(figsize=(5.2,3.4))
ax.plot(lt,R,'k-',label='relative entropy $R(t)$');ax.plot(lt,sig,'r--',label='signal part');ax.plot(lt,disp,'b-.',label='dispersion part');ax.axhline(0.1,color='g',ls=':');ax.set_ylim(0,6)
ax.set_xlabel('forecast time $\\lambda t$');ax.set_ylabel('bit');ax.legend(fontsize=8)
fig.tight_layout()
fs.save(fig,'ch23_more2_kleeman',params=dict(x0=x0,s0=s0))
for tv in (0,0.5,1,2): i=np.argmin(abs(lt-tv));print('lt',tv,'R',R[i],'sig',sig[i],'disp',disp[i])
for lev in (1,0.1): i=np.argmax(R<lev);print('R<',lev,'at lt',lt[i])
