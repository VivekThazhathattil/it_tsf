import numpy as np, warnings; warnings.filterwarnings('ignore')
from sklearn.datasets import load_digits
from sklearn.neural_network import MLPClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import train_test_split
from scipy import stats
X,y=load_digits(return_X_y=True); X=X/16.
Xtr,Xte,ytr,yte=train_test_split(X,y,train_size=200,random_state=0,stratify=y)
print('digits, 200 training images, test %d; accuracy over 30 initialisation seeds (same data):'%len(yte))
mlp=np.array([MLPClassifier((32,),max_iter=300,random_state=s).fit(Xtr,ytr).score(Xte,yte) for s in range(30)])
mlp2=np.array([MLPClassifier((64,),max_iter=300,random_state=s).fit(Xtr,ytr).score(Xte,yte) for s in range(30)])
print(' MLP-32: mean %.4f sd %.4f range [%.3f,%.3f] ; MLP-64: mean %.4f sd %.4f'%(mlp.mean(),mlp.std(ddof=1),mlp.min(),mlp.max(),mlp2.mean(),mlp2.std(ddof=1)))
print(' a single seed comparison MLP-64 > MLP-32 holds in %d of 30 seeds; paired t-test over seeds p=%.3f'%(np.sum(mlp2>mlp),stats.ttest_rel(mlp2,mlp).pvalue))
# data split variance
sp=[]
for s in range(30):
    a,b,c,d=train_test_split(X,y,train_size=200,random_state=100+s,stratify=y); sp.append(MLPClassifier((32,),max_iter=300,random_state=0).fit(a,c).score(b,d))
sp=np.array(sp); print(' varying the training subset instead (fixed init seed): sd %.4f (about %.1fx the init-seed sd)'%(sp.std(ddof=1),sp.std(ddof=1)/mlp.std(ddof=1)))
lr=LogisticRegression(C=10,max_iter=3000).fit(Xtr,ytr); print(' LR (deterministic) accuracy %.4f'%lr.score(Xte,yte))
se=np.sqrt(mlp.mean()*(1-mlp.mean())/len(yte)); print(' binomial standard error of the test accuracy itself: %.4f'%se)
# floating-point non-associativity
rng=np.random.default_rng(0); v=(rng.normal(size=10**6)*np.exp(rng.normal(size=10**6)*2)).astype(np.float32)
sums=[np.sum(v[rng.permutation(len(v))],dtype=np.float32) for _ in range(5)]; print('float32 sum of 1e6 numbers in 5 random orders:',sums,' relative spread %.1e ; float64 reference %.6f'%((max(sums)-min(sums))/abs(np.mean(sums)),v.astype(np.float64).sum()))
