# aqd verification part 7: percentile aggregation, rare-event canary sizes
import numpy as np, math
rng=np.random.default_rng(11)
A=rng.lognormal(np.log(0.5),0.4,9000); B=rng.lognormal(np.log(3.0),0.4,1000)
pa,pb=np.percentile(A,99),np.percentile(B,99); allv=np.concatenate([A,B])
print("p99 A",pa,"p99 B",pb,"mean of p99",(pa+pb)/2,"traffic-weighted",0.9*pa+0.1*pb,"pooled p99",np.percentile(allv,99))
print("mean of per-replica means",(A.mean()+B.mean())/2,"pooled mean",allv.mean(),"p50 mean",(np.median(A)+np.median(B))/2,"pooled p50",np.median(allv))
# per-minute p99 averaged
# pooled p99 requires histograms
bins=np.geomspace(0.05,50,400); h=np.histogram(A,bins)[0]+np.histogram(B,bins)[0]; cdf=np.cumsum(h)/h.sum(); print("merged histogram p99",bins[1:][np.searchsorted(cdf,0.99)])
def n_arm(p0,p1,ratio=1.0):
    za=1.959964;zb=0.841621; pb=(p0+ratio*p1)/(1+ratio)
    return ((za*math.sqrt((1+1/ratio)*pb*(1-pb))+zb*math.sqrt(p0*(1-p0)/ratio+p1*(1-p1)))/(p1-p0))**2
for p0,p1 in ((0.001,0.002),(0.01,0.015)): print(p0,p1,"equal n/arm",n_arm(p0,p1),"canary n with 19:1 control",n_arm(p1,p0,19) )
for p0,p1 in ((0.001,0.002),): 
    n=n_arm(p0,p1); print("rare: minutes at 10 req/s canary",n/10/60,"hours",n/10/3600)
