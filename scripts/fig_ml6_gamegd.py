import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
def run(eta,n,ex):
    x,y=1.,0.;P=[(x,y)]
    for _ in range(n):
        if ex: xh,yh=x-eta*y,y+eta*x;x,y=x-eta*yh,y+eta*xh
        else: x,y=x-eta*y,y+eta*x
        P.append((x,y))
    return np.array(P)
fig,(a,b)=plt.subplots(1,2,figsize=(9,3.4))
for i,(ex,lab) in enumerate([(0,'simultaneous GDA'),(1,'extragradient')]):
    P=run(0.1,100,ex);a.plot(P[:,0],P[:,1],color='kr'[i],ls=fs.LS[i],label=lab)
a.plot([0],[0],'bo',ms=4);a.set_xlabel('$x$ (minimiser)');a.set_ylabel('$y$ (maximiser)');a.set_aspect('equal');a.set_ylim(-1.6,2.1);a.set_xlim(-1.7,1.7);a.legend(loc='upper left')
th=np.linspace(-2,2,401);b.plot(th,np.full_like(th,np.log(2)),'k-',label=r'JS (nats)');b.plot(th,np.abs(th),'r--',label=r'$W_1=|\theta|$')
b.set_xlabel(r'shift $\theta$ between two point masses');b.set_ylabel('divergence');b.legend()
fs.save(fig,'ch34_ml_gamegd',params=dict(eta=0.1,steps=100))
