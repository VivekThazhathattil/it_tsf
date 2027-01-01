import numpy as np
rng=np.random.default_rng(2)
def gradnorms(L,n,skip,gain,alpha):
    Ws=[rng.normal(size=(n,n))*gain/np.sqrt(n) for _ in range(L)]
    h=rng.normal(size=n);Js=[]
    for W in Ws:
        a=np.tanh(W@h);J=(1-a**2)[:,None]*W
        if skip: J=np.eye(n)+alpha*J;h=h+alpha*a
        else: h=a
        Js.append(J)
    g=rng.normal(size=n);g/=np.linalg.norm(g);out=[]
    for J in reversed(Js): g=J.T@g;out.append(np.linalg.norm(g))
    return out[::-1]
L=50
for gain in (0.8,1.0,1.5):
    r=np.mean([gradnorms(L,64,0,gain,1) for _ in range(20)],axis=0);print('plain gain',gain,[round(r[i],4) for i in (0,9,24,49)])
for alpha in (1.0,1/np.sqrt(L),0.1,1/L):
    r=np.mean([gradnorms(L,64,1,1.0,alpha) for _ in range(20)],axis=0);print('res alpha %.3f'%alpha,[round(r[i],3) for i in (0,9,24,49)])
