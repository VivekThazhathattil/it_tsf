import numpy as np
from scipy.optimize import brentq
def wf(nu,P):
    mu=brentq(lambda m:np.maximum(m-nu,0).sum()-P,nu.min(),nu.max()+P); return np.maximum(mu-nu,0)
g=np.array([[1,.8],[.8,1]])  # g[k,j] subchannel-1 direct/cross; sub 2 below
G=[np.array([[1,.8],[.8,1]]),np.array([[1,.1],[.1,1]])]  # per subchannel gain matrices
N=np.array([.5,.5]);P=4.
p=np.array([[P/2,P/2],[P/2,P/2]])
def rate(p,k):
    return sum(.5*np.log2(1+G[i][k,k]*p[k,i]/(N[i]+G[i][k,1-k]*p[1-k,i])) for i in range(2))
print('start',[rate(p,k) for k in range(2)])
for it in range(30):
    for k in range(2):
        nu=np.array([(N[i]+G[i][k,1-k]*p[1-k,i])/G[i][k,k] for i in range(2)])
        p[k]=wf(nu,P)
    if it<4 or it==29:print(it,p.round(4).tolist(),[round(rate(p,k),4) for k in range(2)])
# FDMA-like: user1 subch1 only? try: user0 on sub0 only, user1 on sub1 only
q=np.array([[P,0],[0,P]]);print('orthogonal',[rate(q,k) for k in range(2)],sum(rate(q,k) for k in range(2)),'nash sum',sum(rate(p,k) for k in range(2)))
