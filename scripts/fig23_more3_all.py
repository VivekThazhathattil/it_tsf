import os,sys,itertools,math; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt
from scipy.signal import lfilter
rng=np.random.default_rng(23);L2=np.log(2)
def H(p): p=np.asarray(p,float);p=p[p>0];return -np.sum(p*np.log2(p))
def pe(x,d=3,tau=1,norm=True):
    n=len(x)-(d-1)*tau;pats=[tuple(np.argsort(x[i:i+d*tau:tau],kind='stable')) for i in range(n)]
    from collections import Counter
    c=Counter(pats);p=np.array(list(c.values()))/n;h=H(p);return (h/np.log2(math.factorial(d)) if norm else h),c,pats
# A
x=np.array([4,7,9,10,6,11,3,2,5,8]);h,c,pats=pe(x);print('A',h,pe(x,norm=False)[0],c)
rank=[tuple(np.argsort(np.argsort(x[i:i+3]))+1) for i in range(8)];print(rank)
fig,ax=plt.subplots(1,2,figsize=(8.4,3.2));ax[0].plot(np.arange(1,11),x,'ko-')
cols={};cl='rbcmgk'
for i,r in enumerate(rank):
    ax[0].text(i+2,x[i:i+3].min()-1.1,''.join(map(str,r)),ha='center',fontsize=7,color='r')
ax[0].set_ylim(0,12.5);ax[0].set_xlabel('time index $t$');ax[0].set_ylabel('$x_t$')
lab=sorted(set(rank));cnt=[rank.count(l) for l in lab];ax[1].bar(range(len(lab)),cnt,color='0.6');ax[1].set_xticks(range(len(lab)));ax[1].set_xticklabels([''.join(map(str,l)) for l in lab],fontsize=8);ax[1].set_xlabel('ordinal pattern (rank of $x_t,x_{t+1},x_{t+2}$)');ax[1].set_ylabel('count')
fig.tight_layout()
fs.save(fig,'ch23_more3_perm')
# B entropy production 3-ring
def sig(a,b): return (a-b)*np.log(a/b)
print('B',sig(.4,.1),sig(.4,.1)/L2)
def sim(a,b,N=200000):
    u=rng.random(N);step=np.where(u<a,1,np.where(u<a+b,-1,0));s=np.cumsum(step)%3;nij=np.zeros((3,3))
    np.add.at(nij,(s[:-1],s[1:]),1);m=(nij>0)&(nij.T>0);out=0
    for i in range(3):
        for j in range(3):
            if i!=j and nij[i,j]>0 and nij[j,i]>0: out+=nij[i,j]/(N-1)*np.log(nij[i,j]/nij[j,i])
    return out
print('B sim',sim(.4,.1))
bs=np.linspace(.02,.4,20);fig,ax=plt.subplots(figsize=(5.2,3.3));ax.plot(bs/.4,[sig(.4,b)/L2 for b in bs],'k-',label='exact $(a-b)\\ln(a/b)$');ax.plot(bs[::2]/.4,[sim(.4,b)/L2 for b in bs[::2]],'ro',label='estimate from $2\\times10^5$ steps')
ax.set_xlabel('backward/forward probability ratio $b/a$');ax.set_ylabel('entropy production (bit per step)');ax.legend();fs.save(fig,'ch23_more3_ring')
# C net transfer entropy with noisy sensors
def te(x,y):
    # linear Gaussian TE x->y, k=1: 0.5 ln(var(y1|y0)/var(y1|y0,x0))
    y1=y[1:];y0=y[:-1];x0=x[:-1]
    A=np.c_[y0];r1=y1-A@np.linalg.lstsq(A,y1,rcond=None)[0];B=np.c_[y0,x0];r2=y1-B@np.linalg.lstsq(B,y1,rcond=None)[0]
    return .5*np.log(r1.var()/r2.var())/L2
N=400000;phi=.9;z=lfilter([1],[1,-phi],rng.normal(size=N))
sy=np.array([.1,.3,.6,1,1.5,2]);Txy=[];Tyx=[]
sx=.1;
for s in sy:
    xx=z+sx*rng.normal(size=N);yy=z+s*rng.normal(size=N);Txy.append(te(xx,yy));Tyx.append(te(yy,xx))
sz=z.std();print('C',sz,np.round(Txy,4),np.round(Tyx,4))
fig,ax=plt.subplots(figsize=(5.2,3.3));ax.plot(sy/sz,Txy,'ko-',label='$T_{X\\to Y}$ (X: low noise $0.1$)');ax.plot(sy/sz,Tyx,'rs--',label='$T_{Y\\to X}$');ax.set_xlabel('noise-to-signal ratio of sensor $Y$');ax.set_ylabel('transfer entropy (bit)');ax.legend(fontsize=8)
fig.tight_layout()
fs.save(fig,'ch23_more3_nette')
# D Henon
a,b=1.4,.3;v=np.array([.1,.1]);Q=np.eye(2);s=np.zeros(2);hist=[]
for t in range(1,200001):
    x,y=v;J=np.array([[-2*a*x,1],[b,0]]);v=np.array([1-a*x*x+y,b*x]);Q,R=np.linalg.qr(J@Q);s+=np.log(np.abs(np.diag(R)))
    if t>1000 and t%500==0: hist.append((t,s[0]/t,s[1]/t))
l1,l2=s/t;print('D',l1,l2,'sum',l1+l2,np.log(b),'KY',1+l1/abs(l2),'bits',l1/L2)
# horizon: two trajectories
pts=[];v=np.array([.1,.1])
for i in range(1000):v=np.array([1-a*v[0]**2+v[1],b*v[0]])
traj=[]
for i in range(2000):v=np.array([1-a*v[0]**2+v[1],b*v[0]]);traj.append(v.copy())
traj=np.array(traj);xs=traj[:,0]
tt=[]
for rep in range(200):
    i0=rng.integers(0,1500);u=traj[i0].copy();w=u+np.array([1e-10,0]);n=0
    while np.hypot(*(u-w))<0.1 and n<200:
        u=np.array([1-a*u[0]**2+u[1],b*u[0]]);w=np.array([1-a*w[0]**2+w[1],b*w[0]]);n+=1
    tt.append(n)
print('horizon mean',np.mean(tt),'std',np.std(tt),'pred',np.log(0.1/1e-10)/l1)
fig,ax=plt.subplots(1,2,figsize=(8.4,3.3));ax[0].plot(traj[:,0],traj[:,1],'k.',ms=1.5);ax[0].set_xlabel('$x_n$');ax[0].set_ylabel('$y_n$')
h=np.array(hist);ax[1].semilogx(h[:,0],h[:,1],'k-',label='$\\lambda_1$');ax[1].semilogx(h[:,0],h[:,2],'r--',label='$\\lambda_2$');ax[1].axhline(np.log(b)-l1,color='b',ls=':',label='$\\ln b-\\lambda_1$');ax[1].set_xlabel('number of iterations $n$');ax[1].set_ylabel('running exponent (nat/iter.)');ax[1].legend(fontsize=8)
fig.tight_layout()
fs.save(fig,'ch23_more3_henon')
# E: PE vs delay, SampEn
def sampen(x,m=2,r=.2):
    x=(x-x.mean())/x.std();N=len(x);r=r;
    def cnt(m):
        X=np.array([x[i:i+m] for i in range(N-m)]);c=0
        D=np.max(np.abs(X[:,None,:]-X[None,:,:]),axis=2);return (np.sum(D<=r)-len(X))/2
    return -np.log(cnt(m+1)/cnt(m))
Nn=1500
sig_={}
sig_['white noise']=rng.normal(size=Nn)
sig_['AR(1) $\\phi=0.99$']=lfilter([1],[1,-.99],rng.normal(size=Nn))
xx=np.empty(Nn);xx[0]=.3
for i in range(Nn-1):xx[i+1]=4*xx[i]*(1-xx[i])
sig_['logistic $r=4$']=xx
sig_['sine + 10% noise']=np.sin(2*np.pi*np.arange(Nn)/40)+.1*rng.normal(size=Nn)
taus=[1,2,3,5,8,12,20,40];fig,ax=plt.subplots(figsize=(5.2,3.4))
for (nm,s),c,l in zip(sig_.items(),'kbrg',['-','--','-.',':']):
    p=[pe(s,4,t)[0] for t in taus];ax.semilogx(taus,p,c+l+'o',ms=3,label=nm);print('E',nm,'PE tau1',p[0],'SampEn',sampen(s[:800]),'ATrue',p)
ax.set_xlabel('delay $\\tau$ (samples)');ax.set_ylabel('norm. permutation entropy, $d=4$');ax.legend(fontsize=8);ax.set_ylim(0,1.05)
fig.tight_layout()
fs.save(fig,'ch23_more3_pedelay')
