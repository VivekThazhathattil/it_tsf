import numpy as np, warnings; warnings.filterwarnings('ignore')
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_val_score, permutation_test_score
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.pipeline import make_pipeline
rng=np.random.default_rng(1)
cv=StratifiedKFold(5,shuffle=True,random_state=0)
# A: weak real signal
n=60; y=rng.integers(0,2,n); X=rng.normal(size=(n,5))+0.55*np.outer(2*y-1,np.ones(5))*0.5
s,perm,p=permutation_test_score(LogisticRegression(),X,y,cv=cv,n_permutations=999,random_state=0)
print('A: weak signal, n=60: CV accuracy %.3f; permutation null mean %.3f sd %.3f; p=(b+1)/(m+1)=%.3f'%(s,perm.mean(),perm.std(),p))
# B: noise, 1000 features, selection of 10 features
n=40; y=rng.integers(0,2,n); X=rng.normal(size=(n,1000))
Xs=SelectKBest(f_classif,k=10).fit_transform(X,y); leaky=cross_val_score(LogisticRegression(),Xs,y,cv=cv).mean()
pipe=make_pipeline(SelectKBest(f_classif,k=10),LogisticRegression()); honest=cross_val_score(pipe,X,y,cv=cv).mean()
# permutation null of the LEAKY procedure (permute y, then select on all data, then CV)
nl=[]
for _ in range(299):
    yp=rng.permutation(y); Xp=SelectKBest(f_classif,k=10).fit_transform(X,yp); nl.append(cross_val_score(LogisticRegression(),Xp,yp,cv=cv).mean())
nl=np.array(nl); p_leaky=(np.sum(nl>=leaky)+1)/(len(nl)+1)
s2,perm2,p2=permutation_test_score(pipe,X,y,cv=cv,n_permutations=299,random_state=0)
print('B: pure noise, n=40, 1000 features, labels random: leaky CV accuracy %.3f (honest pipeline %.3f)'%(leaky,honest))
print('   permutation null for the leaky procedure: mean %.3f -> p=%.3f ; null for the honest pipeline: mean %.3f -> p=%.3f'%(nl.mean(),p_leaky,perm2.mean(),p2))
# C: exact vs Monte Carlo p-value: two groups of 5, difference of means
a=np.array([5.1,6.3,5.8,7.0,6.6]); b=np.array([4.2,5.0,4.8,5.5,4.9]); from itertools import combinations
allv=np.r_[a,b]; obs=a.mean()-b.mean(); cnt=0;tot=0
for idx in combinations(range(10),5):
    m=np.zeros(10,bool); m[list(idx)]=True; tot+=1; cnt+=(allv[m].mean()-allv[~m].mean())>=obs-1e-12
from scipy import stats
print('C: groups of 5: observed difference %.2f; exact one-sided permutation p = %d/%d = %.4f; Welch t-test one-sided p = %.4f'%(obs,cnt,tot,cnt/tot,stats.ttest_ind(a,b,equal_var=False,alternative='greater').pvalue))
