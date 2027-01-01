import numpy as np, warnings
from scipy import stats
from drift import psi
warnings.filterwarnings('ignore')
rng=np.random.default_rng(0)
ref=rng.normal(0,1,10000)
print('--- PSI/KS vs shift')
for mu,sd in ((0,1),(0.05,1),(0.1,1),(0.25,1),(0.5,1),(1,1),(0,1.3),(0,2)):
    cur=rng.normal(mu,sd,10000); ks=stats.ks_2samp(ref,cur)
    print(mu,sd,'PSI %.4f'%psi(ref,cur),'KS stat %.4f p %.2e'%(ks.statistic,ks.pvalue))
print('--- sample size sensitivity, tiny shift 0.02 sd')
for n in (500,5000,50000,500000):
    r=rng.normal(0,1,n); c=rng.normal(0.02,1,n); ks=stats.ks_2samp(r,c); print(n,'PSI %.5f'%psi(r,c),'KS p %.3g'%ks.pvalue)
print('--- PSI noise under no drift (bins=10)')
for n in (200,1000,10000):
    v=[psi(rng.normal(0,1,n),rng.normal(0,1,n)) for _ in range(500)]; print(n,'mean %.4f p95 %.4f'%(np.mean(v),np.quantile(v,.95)))
print('theory E[PSI]~ (B-1)(1/n1+1/n2)',9*(2/1000))
print('--- multiple testing 100 features alpha .05, no drift')
fa=[sum(stats.ks_2samp(rng.normal(size=500),rng.normal(size=500)).pvalue<0.05 for _ in range(100)) for _ in range(30)]
print('mean false flags per batch',np.mean(fa),'P(any flag)',np.mean(np.array(fa)>0),'Bonferroni',np.mean([sum(stats.ks_2samp(rng.normal(size=500),rng.normal(size=500)).pvalue<0.05/100 for _ in range(100)) for _ in range(30)]))
print('--- chi2 for categorical')
p0=np.array([.5,.3,.2]); c0=rng.multinomial(10000,p0); c1=rng.multinomial(10000,[.45,.33,.22]); print(stats.chi2_contingency(np.vstack([c0,c1]))[:2])
print('--- concept drift: covariate stable, p(y|x) flips')
def gen(n,w,rng): X=rng.standard_normal((n,2)); y=(X@w+0.3*rng.standard_normal(n)>0).astype(int); return X,y
from sklearn.linear_model import LogisticRegression
w1=np.array([1.,1.]); w2=np.array([1.,-1.])
X1,y1=gen(5000,w1,rng); m=LogisticRegression().fit(X1,y1); X2,y2=gen(5000,w2,rng)
print('acc before',m.score(X1[:1000],y1[:1000]),'after',m.score(X2,y2))
for j in range(2): print('feature',j,'PSI %.4f'%psi(X1[:,j],X2[:,j]),'KS p %.3f'%stats.ks_2samp(X1[:,j],X2[:,j]).pvalue)
print('pred score PSI',psi(m.decision_function(X1),m.decision_function(X2)))
# classifier two-sample test / domain classifier
from sklearn.model_selection import cross_val_score
Z=np.r_[X1,X2]; d=np.r_[np.zeros(5000),np.ones(5000)]; print('domain clf AUC',cross_val_score(LogisticRegression(),Z,d,scoring='roc_auc').mean())
print('--- CUSUM on error rate')
def run(seed,h,k=0.05,p0=0.1,p1=0.2,T=400,tchg=200):
    r=np.random.default_rng(seed); err=np.r_[r.random(tchg)<p0,r.random(T-tchg)<p1].astype(float); S=0
    for t,e in enumerate(err):
        S=max(0,S+(e-p0-k))
        if S>h: return t
    return None
for h in (1,2,3,4,5):
    ts=[run(s,h) for s in range(2000)]; fa=np.mean([t is not None and t<200 for t in ts]); dl=[t-200 for t in ts if t is not None and t>=200]
    print('h',h,'false alarm before change %.3f'%fa,'mean delay %.1f'%np.mean(dl),'missed',np.mean([t is None for t in ts]))
print('--- canary sample size')
from scipy.stats import norm
def n_needed(p0,p1,alpha=.05,power=.8):
    za=norm.ppf(1-alpha); zb=norm.ppf(power); pb=(p0+p1)/2
    return (za*np.sqrt(2*pb*(1-pb))+zb*np.sqrt(p0*(1-p0)+p1*(1-p1)))**2/(p1-p0)**2
for p0,p1 in ((.02,.03),(.02,.04),(.10,.11),(.001,.002)): print(p0,p1,'n per arm (one-sided)',int(np.ceil(n_needed(p0,p1))))
print('--- quality gate: binomial CI on accuracy')
for n in (500,2000,10000,100000): print(n,'95%% half width at acc .9: %.4f'%(1.96*np.sqrt(.9*.1/n)),'paired diff n for 1pp sd?')
# McNemar
rng2=np.random.default_rng(5); n=2000; correct_a=rng2.random(n)<.90; flip=rng2.random(n)<.05
correct_b=np.where(flip,~correct_a,correct_a)  # symmetric disagreement
b=(correct_a&~correct_b).sum(); c=(~correct_a&correct_b).sum(); print('A right B wrong',b,'B right A wrong',c,'acc',correct_a.mean(),correct_b.mean())
print('mcnemar exact p',stats.binomtest(b,b+c,.5).pvalue)
# a real improvement: b model fixes 40 of A's errors and breaks 15
print('example 40/15 exact p',stats.binomtest(40,55,.5).pvalue, 'unpaired two-proportion z for same data (acc .90 vs .9125, n=2000)', )
p1_,p2_=.90,.9125; se=np.sqrt(p1_*(1-p1_)/2000+p2_*(1-p2_)/2000); print('unpaired z',(p2_-p1_)/se,'p',2*(1-norm.cdf((p2_-p1_)/se)))
