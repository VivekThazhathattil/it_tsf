import numpy as np, time, os, tempfile, pickle, sys, io, hashlib, json, timeit, warnings
warnings.filterwarnings('ignore'); os.environ['LOKY_MAX_CPU_COUNT']='16'
from scratch import *
rng=np.random.default_rng(0)
# streaming mean/var (Welford) and chunk
x=1e9+rng.standard_normal(10**6)
print('naive var',np.mean(x**2)-np.mean(x)**2,'np.var',x.var(),'true ~1')
def welford_chunks(x,cs):
    n=0;mu=0.0;M2=0.0
    for c in np.array_split(x,max(1,len(x)//cs)):
        nb=len(c); mb=c.mean(); M2b=((c-mb)**2).sum(); d=mb-mu; M2+=M2b+d*d*n*nb/(n+nb); mu+=d*nb/(n+nb); n+=nb
    return mu,M2/n
print('chunked',welford_chunks(x,10**4), x.mean(), x.var())
# memmap
d=tempfile.mkdtemp(); fn=os.path.join(d,'a.dat'); N=20_000_000
mm=np.memmap(fn,dtype='float32',mode='w+',shape=(N,)); 
for i in range(0,N,10**6): mm[i:i+10**6]=rng.standard_normal(10**6).astype('float32')
mm.flush(); del mm
m2=np.memmap(fn,dtype='float32',mode='r',shape=(N,)); s=0.0
t0=time.perf_counter(); 
for i in range(0,N,10**6): s+=float(m2[i:i+10**6].astype(np.float64).sum())
print('memmap file MB',os.path.getsize(fn)/1e6,'mean',s/N,'t',time.perf_counter()-t0); del m2
# float32 vs float64 matmul speed, float16 slow on cpu
A=rng.standard_normal((2000,2000))
for dt in ('float64','float32','float16'):
    B=A.astype(dt); t=min(timeit.repeat(lambda:B@B,number=1,repeat=3)); print(dt,'matmul',t,'GFLOP/s',2*2000**3/t/1e9)
# gradient accumulation equivalence
X=rng.standard_normal((1024,10)); y=(X@np.arange(10)+rng.standard_normal(1024)); w=rng.standard_normal(10)
gfull=2*X.T@(X@w-y)/1024
g=np.zeros(10)
for i in range(0,1024,128): Xb=X[i:i+128]; yb=y[i:i+128]; g+=2*Xb.T@(Xb@w-yb)/1024
print('accum diff',np.abs(g-gfull).max())
# with batchnorm statistic difference
def bn(x): return (x-x.mean(0))/np.sqrt(x.var(0)+1e-5)
print('BN microbatch vs full out diff',np.abs(np.vstack([bn(X[i:i+128]) for i in range(0,1024,128)])-bn(X)).max())
# distributed linear regression via sufficient statistics
sh=np.array_split(np.arange(1024),8); XtX=sum(X[i].T@X[i] for i in sh); Xty=sum(X[i].T@y[i] for i in sh)
print('suff stat diff',np.abs(np.linalg.solve(XtX,Xty)-np.linalg.lstsq(X,y,rcond=None)[0]).max())
# distributed kmeans: workers send (sum,count) 
# data parallel equals big batch for mean loss; unequal shard sizes: mean of means != global mean
sh=[np.arange(0,100),np.arange(100,1024)]
gm=np.mean([2*X[i].T@(X[i]@w-y[i])/len(i) for i in sh],0); print('unequal shard mean of means err',np.abs(gm-gfull).max())
gw=sum(2*X[i].T@(X[i]@w-y[i]) for i in sh)/1024; print('weighted err',np.abs(gw-gfull).max())
# pickle security (benign)
class Evil:
    def __reduce__(self): return (print,('code ran during unpickling',))
blob=pickle.dumps(Evil()); print(len(blob)); pickle.loads(blob)
import pickletools; 
# restricted unpickler
class RU(pickle.Unpickler):
    def find_class(s,mod,name):
        if mod=='builtins' and name in ('print','eval','exec'): raise pickle.UnpicklingError('blocked %s.%s'%(mod,name))
        return super().find_class(mod,name)
try: RU(io.BytesIO(blob)).load()
except Exception as e: print(e)
# sklearn model pickle sizes
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.datasets import make_classification
import joblib
Xc,yc=make_classification(2000,20,random_state=0)
lr=LogisticRegression(max_iter=1000).fit(Xc,yc); rf=RandomForestClassifier(100,random_state=0).fit(Xc,yc)
for nm,m in (('lr',lr),('rf',rf)):
    f=os.path.join(d,nm+'.joblib'); joblib.dump(m,f); f2=os.path.join(d,nm+'.joblib.z'); joblib.dump(m,f2,compress=3)
    print(nm,'pickle bytes',len(pickle.dumps(m)),'joblib',os.path.getsize(f),'compressed',os.path.getsize(f2),'roundtrip equal',np.array_equal(joblib.load(f).predict(Xc),m.predict(Xc)))
print('npz of lr coef',np.savez(os.path.join(d,'lr.npz'),w=lr.coef_,b=lr.intercept_), os.path.getsize(os.path.join(d,'lr.npz')))
# checkpoint resume exactness
def train(steps,w0,v0,rng_state,lr=0.05,beta=0.9,ckpt_at=None):
    w=w0.copy(); v=v0.copy(); r=np.random.default_rng(); r.bit_generator.state=rng_state; saved=None
    for t in range(steps):
        if ckpt_at==t: saved=(w.copy(),v.copy(),r.bit_generator.state)
        idx=r.integers(0,1024,32); g=2*X[idx].T@(X[idx]@w-y[idx])/32; v=beta*v+g; w=w-lr*v
    return w,v,r.bit_generator.state,saved
r0=np.random.default_rng(7).bit_generator.state
wf,vf,_,saved=train(400,np.zeros(10),np.zeros(10),r0,ckpt_at=200)
w1,v1,rs1=saved
wa,_,_,_=train(200,w1,v1,rs1); print('resume full state diff',np.abs(wa-wf).max())
wb,_,_,_=train(200,w1,np.zeros(10),rs1); print('resume w/o momentum diff',np.abs(wb-wf).max())
r_new=np.random.default_rng(99).bit_generator.state; wc,_,_,_=train(200,w1,v1,r_new); print('resume w/o rng diff',np.abs(wc-wf).max())
# seeds & fp non-assoc parallel
v=rng.standard_normal(10**6).astype(np.float32); print('sum float32 orders',float(v.sum()),float(v[::-1].sum()),float(np.sort(v).sum()), float(v.astype(np.float64).sum()))
# global seed vs generators, spawn
ss=np.random.SeedSequence(42); kids=ss.spawn(3); print([np.random.default_rng(k).integers(0,1000,3).tolist() for k in kids])
print([np.random.default_rng(s).integers(0,1000,3).tolist() for s in (0,1,2)])
# same seed in each worker
np.random.seed(0); a=np.random.rand(2); np.random.seed(0); b=np.random.rand(2); print(a,b)
# data hash
h=hashlib.sha256(Xc.tobytes()).hexdigest()[:12]; Xc2=Xc.copy(); Xc2[0,0]+=1e-12; print(h,hashlib.sha256(Xc2.tobytes()).hexdigest()[:12])
import sklearn,scipy; print(np.__version__,scipy.__version__,sklearn.__version__)
