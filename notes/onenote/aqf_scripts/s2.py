import numpy as np, math, hashlib
from scipy import stats, optimize
rng=np.random.default_rng(4)
# routing cascade: small model quality q_s(difficulty), big q_b; router with noisy difficulty estimate
n=200000; diff=rng.beta(2,3,n)
qs=1-1.2*diff; qs=np.clip(qs,0,1); qb=np.clip(1-0.4*diff,0,1)
cs,cb=1,20
for noise in [0.0,0.15,0.4]:
    est=diff+noise*rng.standard_normal(n)
    for th in [0.3,0.5]:
        big=est>th; q=np.where(big,qb,qs).mean(); c=np.where(big,cb,cs).mean()
        print('R routing noise',noise,'th',th,'frac big',round(big.mean(),3),'quality',round(q,3),'cost',round(c,2))
print('R all small',qs.mean(),cs,'all big',qb.mean(),cb)
# resume screening four-fifths
n1,n2=60000,40000; 
s1=rng.normal(0.0,1,n1);s2=rng.normal(-0.3,1,n2)  # score distributions differ
th=np.percentile(np.r_[s1,s2],90)
r1=(s1>th).mean();r2=(s2>th).mean();print('S10 selection rates',r1,r2,'ratio',r2/r1)
# capacity of 100K apps/week
print('S10 apps/week 100000 -> per sec avg',100000/(7*86400),'tokens 100k*4k',100000*4000/1e9,'B tokens/week')
# anomaly detection with seasonal baseline
T=24*60*14; t=np.arange(T); x=100+30*np.sin(2*np.pi*t/1440)+rng.normal(0,5,T); x[-300:-280]+=40
# seasonal median baseline by minute-of-day from prior 7 days
res=np.zeros(T); 
for i in range(1440*7,T):
    hist=x[i-1440*np.arange(1,8)]; med=np.median(hist); mad=np.median(abs(hist-med))*1.4826; res[i]=(x[i]-med)/max(mad,1e-3)
fa=(abs(res[1440*7:-300])>4).mean(); print('S11 false alarm rate per minute',fa,'per day',fa*1440,'detected spike',(res[-300:-280]>4).mean())
nz=(abs(x[1440*7:-300]-100)>0).mean()
# naive static threshold
print('S11 static 3sigma of global',((x[1440*7:-300]>100+3*x.std())).mean())
# dynamic pricing: demand D(p)=a p^-e
for e in [1.5,2,3]:
    c=10; pstar=c*e/(e-1); print('S12 elasticity',e,'opt price',pstar)
# notification knapsack: value v_i, fatigue cost; send top by v-lambda; show with budget
v=rng.exponential(1,10000); B=1000; thr=np.sort(v)[-B]; print('S13 top-B threshold',thr,'captured value share',v[v>=thr].sum()/v.sum())
# eval platform sample size: detect 2pt drop from 80%
p0=0.80;p1=0.78;
n_req=((1.96*math.sqrt(2*p0*(1-p0))+0.84*math.sqrt(p0*(1-p0)+p1*(1-p1)))**2)/(p0-p1)**2; print('S14 n per arm',n_req)
# paired: disagreement rate 8%
d=0.08;print('S14 paired n (McNemar approx) for 2pt diff',((1.96+0.84)**2*d)/(0.02**2))
# generative media
print('S15 video latent tokens 5s 24fps 720p: frames 120, compress 4x temporal 8x8 spatial patch2:',(120//4)*(720//8//2)*(1280//8//2))
tk=(120//4)*(720//16)*(1280//16);print('S15 tokens',tk,'attn pairs',tk**2/1e9,'G per layer per step; FLOPs ~4*d*T^2 per layer d=3072,L=30 -> per step TFLOP',4*3072*tk**2*30/1e12)
print('S15 50 steps x2 (cfg) PFLOP', 4*3072*tk**2*30*100/1e15)
# fair queue
# memory: recall vs token budget? hierarchical summary compression
print('S16 history 1 yr 20 msgs/day 60 tok',365*20*60/1e6,'M tokens')
# merkle diff
files={f'f{i}':str(i) for i in range(10000)}; 
h=lambda s:hashlib.sha256(s.encode()).hexdigest()
def tree(files):
    # 2 level: directory buckets of 100
    dirs={}
    for k,v in files.items(): dirs.setdefault(int(k[1:])//100,[]).append(h(v))
    return {d:h(''.join(v)) for d,v in dirs.items()}
t0=tree(files); files['f4242']='changed'; t1=tree(files); dd=[d for d in t0 if t0[d]!=t1[d]]; print('S17 changed dirs',dd,'rehash files',len(dd)*100,'of',10000)
