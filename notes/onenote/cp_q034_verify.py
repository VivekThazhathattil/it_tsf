import numpy as np
h=lambda p:-(p*np.log2(p)+(1-p)*np.log2(1-p))
print('Q606 h(.11)',h(.11))
print('Q610 H(Y|X)',h(.1),'H(Y|Z)',h(.1*.9*2))
print('Q611',1+2*h(.1))
print('Q613 C',1-h(.11))
print('Q614 IG',1-h(.1))
print('Q617 Shannon',h(.11),'a2',-np.log2(.89**2+.11**2),'inf',-np.log2(.89))
r=.8;s2=1-r*r;print('Q620',.5*np.log2(2*np.pi*np.e*s2),.5*np.log2(2*np.pi*np.e*s2)+np.log2(2))
print('Q616 ok'); 
rng=np.random.default_rng(1)
def H(c):
    p=c[c>0]/c.sum();return -(p*np.log2(p)).sum()
for N,K in [(500,8),(200,8)]:
    bj=[];bc=[];mj=[];mc=[]
    for _ in range(2000):
        x=rng.integers(0,K,N);y=rng.integers(0,K,N)
        cj=np.bincount(x*K+y,minlength=K*K);cx=np.bincount(x,minlength=K)
        Hj=H(cj);Hx=H(cx);kj=(cj>0).sum();kx=(cx>0).sum()
        bj.append(Hj);bc.append(Hj-Hx)
        mj.append(Hj+(kj-1)/(2*N*np.log(2)));mc.append(Hj-Hx+(kj-kx)/(2*N*np.log(2)))
    print(N,K,'joint true',2*np.log2(K),'plug',np.mean(bj),'MM',np.mean(mj),'| cond true',np.log2(K),'plug',np.mean(bc),'MM',np.mean(mc),'theory bias joint',-(K*K-1)/(2*N*np.log(2)),'cond',-(K*K-K)/(2*N*np.log(2)))
