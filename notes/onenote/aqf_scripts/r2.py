import numpy as np, math
from scipy import stats
rng=np.random.default_rng(6)
def bc_cost(T,eps,trials=4000):
    cost=np.zeros(trials)
    for i in range(trials):
        slips=rng.random(T)<eps
        if slips.any(): cost[i]=T-np.argmax(slips)
    return cost.mean()
for T in [10,50,100,200]:
    eps=0.01; print('B1 T',T,'BC cost',bc_cost(T,eps),'T^2 eps/2',T*T*eps/2,'DAgger ~ T eps',T*eps)
T=300;true=np.sin(np.arange(T)*0.05);K=20
preds=[true[t:t+K]+0.1*rng.standard_normal(min(K,T-t)) for t in range(T)]
ens=np.zeros(T);wt=np.zeros(T)
for t,p in enumerate(preds):
    w=np.exp(-0.1*np.arange(len(p))); ens[t:t+len(p)]+=w*p; wt[t:t+len(p)]+=w
ens/=wt
first=np.array([p[0] for p in preds])
print('B2 step-to-step jitter first-action',np.std(np.diff(first-true)),'ensembled',np.std(np.diff(ens-true)))
def cp(k,n,a=0.05):
    lo=stats.beta.ppf(a/2,k,n-k+1) if k>0 else 0; hi=stats.beta.ppf(1-a/2,k+1,n-k) if k<n else 1; return lo,hi
for k,n in [(8,10),(16,20),(40,50),(80,100),(0,30)]:
    print('B3',k,n,np.round(cp(k,n),3))
p1,p2=0.7,0.8;n=((1.96*math.sqrt(2*0.75*0.25)+0.84*math.sqrt(p1*(1-p1)+p2*(1-p2)))**2)/(p2-p1)**2;print('B3 n per policy',n)
c=0.55*math.sqrt(10)
for n in [10,30,60,100]:print('B4 n',n,'pred success',1-c*n**-0.5)
for v in [0.5,1.0,1.5,2.0]: print('B5 v',v,'d_stop',v*0.1+v*v/(2*3.0),'max speed for 0.5 m margin',-3.0*0.1+math.sqrt((3.0*0.1)**2+2*3.0*0.5))
print('B6 cloud loop Hz',1/0.38,'onboard',1/0.1)
print('B8 modular chain',0.99*0.98*0.99)
c=3e8;f=77e9;print('B9 doppler Hz',2*10*f/c,'wavelength mm',c/f*1000)
print('B10 GB/s',8*36*1.2e6*1.5/1e9,'TB/h',8*36*1.2e6*1.5*3600/1e12)
print('B11 hours',1e8/30,'segments',1e8/30*360,'PQ64B TB',1e8/30*360*64/1e12)
