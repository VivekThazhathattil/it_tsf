import numpy as np, warnings; warnings.filterwarnings('ignore')
from sklearn.neural_network import MLPRegressor
rng=np.random.default_rng(0)
# 1) saturation: f(x1,x2)=min(x1,1)+0.5*x2 (a saturating unit); instance x=(2,1), baseline 0
f=lambda x:np.minimum(x[...,0],1.)+0.5*x[...,1]
x=np.array([2.,1.]); b=np.zeros(2)
gr=np.array([0.,0.5]); print('saliency (gradient at x):',gr,'  f(x)-f(b)=',f(x)-f(b))
def ig(grad,x,b,m):
    a=(np.arange(m)+0.5)/m; G=np.array([grad(b+ai*(x-b)) for ai in a]); return (x-b)*G.mean(0)
grad=lambda z:np.array([1.0 if z[0]<1 else 0.0,0.5])
for m in (2,10,100): a=ig(grad,x,b,m); print(' IG, m=%3d steps: %s  sum %.3f'%(m,np.round(a,3),a.sum()))
# 2) tiny MLP with hand-coded gradient: completeness error vs steps
X=rng.uniform(-2,2,size=(1500,3)); y=np.sin(X[:,0])*X[:,1]+0.5*X[:,2]**2
net=MLPRegressor((16,16),activation='tanh',max_iter=3000,random_state=0).fit(X,y)
W=net.coefs_; B=net.intercepts_
def fwd(z): 
    h=z
    for i in range(len(W)-1): h=np.tanh(h@W[i]+B[i])
    return (h@W[-1]+B[-1])[0]
def grad_net(z):
    hs=[z]; 
    for i in range(len(W)-1): hs.append(np.tanh(hs[-1]@W[i]+B[i]))
    d=W[-1][:,0]
    for i in range(len(W)-2,-1,-1): d=W[i]@(d*(1-hs[i+1]**2))
    return d
xt=np.array([1.5,1.2,-1.0]); bt=np.zeros(3); print('tiny MLP: f(x)=%.4f f(baseline)=%.4f difference %.4f'%(fwd(xt),fwd(bt),fwd(xt)-fwd(bt)))
for m in (1,5,20,100,500):
    a=ig(grad_net,xt,bt,m); print(' IG m=%3d: %s  sum %.4f  completeness error %.1e'%(m,np.round(a,3),a.sum(),abs(a.sum()-(fwd(xt)-fwd(bt)))))
print(' gradient*input:',np.round(grad_net(xt)*(xt-bt),3),' sum %.4f'%(grad_net(xt)*(xt-bt)).sum())
# gradient check
e=1e-6; print(' gradient check:',np.max(np.abs(grad_net(xt)-np.array([(fwd(xt+e*np.eye(3)[i])-fwd(xt-e*np.eye(3)[i]))/(2*e) for i in range(3)]))))
print(' baseline dependence: IG with baseline (1,1,1):',np.round(ig(grad_net,xt,np.ones(3),500),3))
