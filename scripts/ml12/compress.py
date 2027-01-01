import numpy as np
from sklearn.datasets import load_digits
from sklearn.model_selection import train_test_split
def softmax(z,T=1.0): z=z/T; z=z-z.max(1,keepdims=True); e=np.exp(z); return e/e.sum(1,keepdims=True)
class Net:
    """relu MLP with softmax output; params list of (W,b)"""
    def __init__(s,sizes,rng): s.W=[rng.standard_normal((a,b))*np.sqrt(2/a) for a,b in zip(sizes[:-1],sizes[1:])]; s.b=[np.zeros(b) for b in sizes[1:]]; s.mask=[np.ones_like(W) for W in s.W]
    def fwd(s,X,W=None):
        W=W or s.W; h=X
        for i,(w,b) in enumerate(zip(W,s.b)): h=h@w+b; h=np.maximum(h,0) if i<len(W)-1 else h
        return h
    def acc(s,X,y,W=None): return (s.fwd(X,W).argmax(1)==y).mean()
    def train(s,X,y,rng,epochs=60,lr=0.05,bs=32,target=None,T=1.0,alpha=0.0,wd=0.0):
        """loss=(1-alpha)*CE(hard)+alpha*T^2*CE(soft teacher probs at T); target = teacher logits"""
        n=len(y); Y=np.eye(10)[y]; vel=[np.zeros_like(w) for w in s.W]
        for ep in range(epochs):
            for idx in np.array_split(rng.permutation(n),max(1,n//bs)):
                h=[X[idx]]; 
                for i,(w,b) in enumerate(zip(s.W,s.b)): z=h[-1]@w+b; h.append(np.maximum(z,0) if i<len(s.W)-1 else z)
                p=softmax(h[-1]); d=(1-alpha)*(p-Y[idx])
                if target is not None and alpha>0: d=d+alpha*T*(softmax(h[-1],T)-softmax(target[idx],T))   # T^2 * (1/T)(q-t)
                d/=len(idx)
                for i in range(len(s.W)-1,-1,-1):
                    gw=h[i].T@d+wd*s.W[i]; gb=d.sum(0)
                    if i>0: d=(d@s.W[i].T)*(h[i]>0)
                    vel[i]=0.9*vel[i]-lr*gw*s.mask[i]; s.W[i]=(s.W[i]+vel[i])*s.mask[i]; s.b[i]-=lr*gb
def data(seed=0):
    X,y=load_digits(return_X_y=True); X=X/16.0
    return train_test_split(X,y,test_size=0.4,random_state=seed,stratify=y)
def quant_sym(w,bits,axis=None):
    qmax=2**(bits-1)-1
    s=(np.abs(w).max(axis=axis,keepdims=True) if axis is not None else np.abs(w).max())/qmax
    q=np.clip(np.round(w/s),-qmax,qmax); return q*s,q,s
