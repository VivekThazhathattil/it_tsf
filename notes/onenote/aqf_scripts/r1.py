import numpy as np, math
from scipy import stats
rng=np.random.default_rng(5)
# anomaly pooled
T=1440*14;t=np.arange(T);x=100+30*np.sin(2*np.pi*t/1440)+rng.normal(0,5,T);x[-300:-280]+=40
res=np.zeros(T)
for i in range(1440*7,T):
    idx=np.concatenate([i-1440*k+np.arange(-5,6) for k in range(1,8)]);h=x[idx]
    med=np.median(h);mad=np.median(abs(h-med))*1.4826; res[i]=(x[i]-med)/mad
print('S11 pooled false alarm/day',(abs(res[1440*7:-300])>4).mean()*1440,'detect',(res[-300:-280]>4).mean())
# Tesla: stereo/mono depth error
# stereo: Z=fB/d, sigma_Z = Z^2 sigma_d/(fB)
f=1000;B=0.3
for Z in [10,30,60,100]:
    print('R1 stereo Z',Z,'sigma_Z',Z**2*0.25/(f*B))
# mono via ground plane: Z=f h/(v-v0); sigma_Z=Z^2 sigma_v/(f h)
h=1.4
for Z in [10,30,60,100]:
    print('R1 ground-plane Z',Z,'sigma_Z for 1px',Z**2*1/(f*h), 'row offset',f*h/Z)
# R2 rare-event class imbalance: focal loss weight
for p in [0.5,0.9,0.99,0.999]:
    g=2; print('R2 p_t',p,'CE',-math.log(p),'focal',(1-p)**g*-math.log(p),'ratio',((1-p)**g))
# samples needed to see 100 positives at rate 1e-6
print('R2 frames for 100 positives at 1e-6:',100/1e-6,'; at 30fps x 8 cameras: hours',100/1e-6/(30*3600))
# importance: base rate 1e-5, classifier with TPR .9, FPR 1e-3: precision
pi=1e-5;tpr=.9;fpr=1e-3;print('R2 trigger precision',tpr*pi/(tpr*pi+fpr*(1-pi)))
for fpr in [1e-3,1e-4,1e-5]:
    print('R2 fpr',fpr,'precision',tpr*pi/(tpr*pi+fpr*(1-pi)),'uploads per 1e9 frames',fpr*1e9+tpr*pi*1e9)
# R3 auto-label audit sample size: estimate error rate 2% with margin 0.5%
print('R3 audit n',1.96**2*0.02*0.98/0.005**2)
# label noise effect: precision of a human label 98% vs model
# R4 shift: domain classifier AUC
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
Xa=rng.standard_normal((5000,20));Xb=rng.standard_normal((5000,20));Xb[:,3]+=0.3
X=np.r_[Xa,Xb];y=np.r_[np.zeros(5000),np.ones(5000)]
idx=rng.permutation(10000);tr,te=idx[:7000],idx[7000:]
m=LogisticRegression(max_iter=500).fit(X[tr],y[tr]);print('R4 AUC shift 0.3 sd in 1 of 20 features',roc_auc_score(y[te],m.predict_proba(X[te])[:,1]))
print('R4 KS on that feature',stats.ks_2samp(Xa[:,3],Xb[:,3]))
Xb2=rng.standard_normal((5000,20));X=np.r_[Xa,Xb2];m=LogisticRegression(max_iter=500).fit(X[tr],y[tr]);print('R4 AUC no shift',roc_auc_score(y[te],m.predict_proba(X[te])[:,1]))
# R5 quantization per-tensor vs per-channel with outlier channel
W=rng.standard_normal((256,512))*0.05; W[7]*=40
def q(W,axis=None):
    s=(np.abs(W).max(axis=axis,keepdims=True) if axis is not None else np.abs(W).max())/127
    return np.round(W/s)*s
x=rng.standard_normal((512,200))
y0=W@x
for name,Wq in [('per-tensor',q(W)),('per-channel',q(W,1))]:
    e=Wq@x-y0; mask=np.ones(256,bool);mask[7]=False
    print('R5',name,'rel err overall',np.linalg.norm(e)/np.linalg.norm(y0),'rel err normal channels',np.linalg.norm(e[mask])/np.linalg.norm(y0[mask]))
# R6 ring buffer
class Ring:
    def __init__(s,n):s.b=[None]*n;s.n=n;s.h=0;s.c=0
    def push(s,x):
        s.b[(s.h+s.c)%s.n]=x
        if s.c<s.n:s.c+=1
        else:s.h=(s.h+1)%s.n
    def snap(s):return [s.b[(s.h+i)%s.n] for i in range(s.c)]
r=Ring(4)
for i in range(10):r.push(i)
print('R6',r.snap())
print('R6 memory 10 kHz x 6 channels float32, 2 s window',10000*6*4*2/1e3,'KB')
# R7 minADE minFDE
def metrics(pred,gt,mask):
    # pred (N,K,T,2), gt (N,T,2), mask (N,T)
    d=np.linalg.norm(pred-gt[:,None],axis=-1)           # N,K,T
    m=mask[:,None,:]
    ade=(d*m).sum(-1)/m.sum(-1)                             # N,K
    last=mask.shape[1]-1-np.argmax(mask[:,::-1],axis=1)
    fde=np.take_along_axis(d,last[:,None,None].repeat(pred.shape[1],1),2)[...,0]
    return ade.min(1),fde.min(1),(fde.min(1)>2.0)
N,K,T=1000,6,80; gt=np.cumsum(np.tile([0.5,0.0],(N,T,1))+0.02*rng.standard_normal((N,T,2)),1)
mask=np.ones((N,T),bool); L=rng.integers(20,T+1,N); mask=np.arange(T)[None]<L[:,None]
pred=gt[:,None]+rng.standard_normal((N,K,1,2))*0.8+0.01*rng.standard_normal((N,K,T,2))
a,f,miss=metrics(pred,gt,mask); print('R7 minADE',a.mean(),'minFDE',f.mean(),'miss',miss.mean())
# K effect with Gaussian offsets: expected min
for K_ in [1,3,6,12]:
    p=gt[:,None]+rng.standard_normal((N,K_,1,2))*0.8;a,f,_=metrics(p,gt,mask);print('R7 K',K_,'minFDE',f.mean())
# R8 safety case: rule of three
for miles in [1e6,1e8]:
    print('R8 miles',miles,'95% upper bound failure rate per mile',3/miles)
h_rate=1.1e-8 # human fatality ~1.1 per 100M miles? i.e. 1.1e-8 -> miles to show better w/ 0 failures
print('R8 miles to demo < 1.1e-8 fatal/mile with 95% conf and zero events',3/1.1e-8,'at 1e7 miles/yr fleet years',3/1.1e-8/1e7)
# R9 hard braking +15%
for base in [200,1000,5000]:
    c1=base;c2=base*1.15;n=10*base  # scenarios 
    # poisson counts compare
    from scipy.stats import poisson
    pval=1-stats.poisson.cdf(c2-1,c1) if False else None
    # conditional binomial test of equal rates
    pv=stats.binomtest(int(c2),int(c1+c2),0.5).pvalue; print('R9 events baseline',base,'new',int(c2),'p',pv)
# R10 sensor fusion inverse variance
s_cam=1.0;s_rad=0.3; w=1/s_cam**2/(1/s_cam**2+1/s_rad**2); print('R10 fused sigma',1/math.sqrt(1/s_cam**2+1/s_rad**2),'w_cam',w)
for Z in [30,100]: print('R10 camera sigma at',Z,Z**2*1/(1000*1.4))
