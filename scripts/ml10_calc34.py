import numpy as np, warnings; warnings.filterwarnings('ignore')
from sklearn.datasets import load_digits
from sklearn.linear_model import LogisticRegression
from sklearn.neural_network import MLPClassifier
from sklearn.model_selection import train_test_split
from scipy.optimize import minimize
X,y=load_digits(return_X_y=True); m=(y==3)|(y==8); X=X[m]/16.; y=(y[m]==8).astype(int)
Xtr,Xte,ytr,yte=train_test_split(X,y,test_size=0.4,random_state=0); s=2*yte-1
lr=LogisticRegression(C=10,max_iter=5000).fit(Xtr,ytr); w=lr.coef_[0]; b=lr.intercept_[0]
print('digits 3 vs 8, 64 pixels in [0,1]: clean test accuracy of LR %.3f; ||w||_1=%.1f ||w||_2=%.2f'%(lr.score(Xte,yte),np.abs(w).sum(),np.linalg.norm(w)))
def acc_lin(w,b,eps,norm='inf'):
    z=Xte@w+b; marg=s*z; red=eps*np.abs(w).sum() if norm=='inf' else eps*np.linalg.norm(w); return np.mean(marg-red>0)   # exact worst case for a linear model
for eps in (0,0.05,0.1,0.2,0.3): print(' eps_inf %.2f: exact worst-case accuracy of LR %.3f'%(eps,acc_lin(w,b,eps)))
print(' L2 attack: eps_2 = 1,2,3:',[round(acc_lin(w,b,e,'2'),3) for e in (1,2,3)])
# adversarial training (exact inner max for linear model): loss = log(1+exp(-s*(w.x+b)+eps*||w||_1))
def advfit(eps):
    sg=2*ytr-1; f=lambda p:np.mean(np.logaddexp(0,-sg*(Xtr@p[:64]+p[64])+eps*np.abs(p[:64]).sum()))+1e-3*np.sum(p[:64]**2)
    return minimize(f,np.r_[w,b],method='L-BFGS-B',options={'maxiter':500}).x
for eps_t in (0.1,0.2):
    p=advfit(eps_t); print(' adversarially trained (eps_train=%.1f): clean acc %.3f, worst-case acc at eps 0.1/0.2/0.3: %s ; ||w||_1=%.1f'%(eps_t,np.mean(s*(Xte@p[:64]+p[64])>0),[round(acc_lin(p[:64],p[64],e),3) for e in (0.1,0.2,0.3)],np.abs(p[:64]).sum()))
# MLP: FGSM vs PGD (white box) with manual gradients of the margin loss
net=MLPClassifier((32,),activation='tanh',max_iter=3000,random_state=0).fit(Xtr,ytr); W1,W2=net.coefs_; b1,b2=net.intercepts_
logit=lambda Z:np.tanh(Z@W1+b1)@W2[:,0]+b2[0]
def glogit(Z): h=np.tanh(Z@W1+b1); return (1-h**2)*W2[:,0]@W1.T
print('MLP 64-32-1 tanh: clean accuracy %.3f'%np.mean(s*logit(Xte)>0))
def attack(eps,steps,alpha=None,Tscale=1.0):
    Z=Xte.copy(); a=alpha or eps/steps*2.5 if steps>1 else eps
    for _ in range(steps):
        z=logit(Z)*Tscale; p=1/(1+np.exp(-np.clip(s*z,-700,700)))   # gradient of cross-entropy loss wrt input: -(1-p)*s*dz/dx
        g=-(1-p)[:,None]*s[:,None]*glogit(Z)*Tscale
        Z=np.clip(Z+a*np.sign(g),0,1) if steps>1 else np.clip(Z+eps*np.sign(g),0,1)
        if steps>1: Z=np.clip(Z,Xte-eps,Xte+eps)
    return np.mean(s*logit(Z)>0)
for eps in (0.05,0.1,0.2): print(' eps %.2f: FGSM robust accuracy %.3f ; PGD-20 %.3f'%(eps,attack(eps,1),attack(eps,20)))
print(' gradient masking: multiply logits by 1000 (same predictions, saturated softmax): FGSM eps 0.2 robust accuracy %.3f (looks robust), PGD on the unsaturated margin %.3f'%(attack(0.2,1,Tscale=1000.),attack(0.2,20)))
