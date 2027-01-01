import numpy as np, scipy.linalg as sl
rng=np.random.default_rng(3)
print("== N DAE score link, Gaussian")
s2,sg2=2.0,0.5;xt=np.linspace(-3,3,5);r=xt*s2/(s2+sg2);print('(r-x)/sigma^2',(r-xt)/sg2,' grad log p_sigma',-xt/(s2+sg2))
print("== reparam vs score-function variance: d/dmu E[z^2], z~N(mu,1), mu=1")
mu=1.0;N=10**6;e=rng.normal(size=N);z=mu+e
rep=2*z;sf=z**2*(z-mu);print('true',2*mu,'reparam mean/std',rep.mean(),rep.std(),' score-fn mean/std',sf.mean(),sf.std())
print("== sparse AE KL penalty: rho=0.05, rhohat=0.2:",0.05*np.log(.05/.2)+.95*np.log(.95/.8))
print("== O GAN: JS for shifted point masses, W; gradient of saturating vs non-saturating")
print('JS = log2 =',np.log(2),' W1 = |theta|')
D=np.array([1e-4,1e-2,.1,.5,.9]);print('D(G(z)):',D,'\n d/dD log(1-D) (saturating):',-1/(1-D),'\n d/dD -log D (non-sat):',-1/D)
# in terms of logit a: D=sigmoid(a): d/da log(1-D)= -D ; d/da -logD = -(1-D)
print('wrt logit a: saturating -D:',-D,' non-sat -(1-D):',-(1-D))
print("== bilinear game min_x max_y xy")
def gda(eta,n,ex=False):
    x,y=1.,0.;r=[]
    for _ in range(n):
        if ex: xh,yh=x-eta*y,y+eta*x;x,y=x-eta*yh,y+eta*xh
        else: x,y=x-eta*y,y+eta*x
        r.append(np.hypot(x,y))
    return r
eta=0.1;g=gda(eta,100);e=gda(eta,100,True);print('simul GDA radius after 100:',g[-1],' theory (1+eta^2)^(n/2)',(1+eta**2)**50,' extragradient',e[-1],' theory',((1-eta**2)**2+eta**2)**50**0 if False else (( (1-eta**2)**2+eta**2)**0.5)**100)
print("== P PINN loss conditioning: -u''=f, u=sum a_k sin(k pi x)")
for K in (4,8,16,32): print(K,'Hessian diag ratio',(K*np.pi)**4/np.pi**4,'  data-loss Hessian ratio 1')
# GD rate on one mode with eta<2/lmax
K=32;lam=(np.arange(1,K+1)*np.pi)**4/2;eta=1/lam.max();print('GD iterations to reduce mode k=1 by 1e-3: ',np.log(1e-3)/np.log(1-eta*lam[0]))
print("== Q operator singular values")
n=256;x=np.arange(n)/n
# antiderivative on [0,1]
Aint=np.tril(np.ones((n,n)))/n;s=np.linalg.svd(Aint,compute_uv=False);print('antiderivative s_k*k:',s[[0,1,3,9,31]]*np.array([1,2,4,10,32]), 'rank for 1e-2 rel err (tail energy)',np.argmax(np.sqrt(1-np.cumsum(s**2)/np.sum(s**2))<1e-2)+1)
# heat semigroup on periodic
k=np.fft.fftfreq(n,1/n)*2*np.pi;
Hh=np.real(np.fft.ifft(np.exp(-0.01*k**2)[:,None]*np.fft.fft(np.eye(n),axis=0),axis=0));s=np.linalg.svd(Hh,compute_uv=False);print('heat t=0.01 sing vals',s[[0,2,4,10,20]], 'rank s>1e-3',np.sum(s>1e-3))
# advection: translation by c
c=0.3;kk=np.fft.fftfreq(n,1/n)*2*np.pi;Tm=np.real(np.fft.ifft(np.exp(-1j*kk*c)[:,None]*np.fft.fft(np.eye(n),axis=0),axis=0));s=np.linalg.svd(Tm,compute_uv=False);print('translation sing vals min/max',s.min(),s.max(),'rank s>1e-3',np.sum(s>1e-3))
# but on a band-limited input class with KL decay -> still full rank; effect of a single shock: low-rank approx of snapshot family u(x-ct), u=tanh((x)/0.02)
def fam(w):
    X=np.linspace(0,1,512,endpoint=False);ts=np.linspace(0,1,200);return np.array([np.tanh((((X-0.5*t-0.25)+.5)%1-.5)/w) for t in ts]).T
for w in (0.2,0.02):
    s=np.linalg.svd(fam(w),compute_uv=False);print('shock width',w,'modes for 1% energy:',np.argmax(np.sqrt(1-np.cumsum(s**2)/np.sum(s**2))<0.01)+1)
print("== FNO resolution invariance")
def spec(u,Wk,m):
    uh=np.fft.rfft(u)/len(u);o=np.zeros(len(u)//2+1,complex);o[:m]=Wk[:m]*uh[:m];return np.fft.irfft(o*len(u),n=len(u))
m=8;Wk=rng.normal(size=m)+1j*rng.normal(size=m)
f=lambda x:np.sin(2*np.pi*x)+0.3*np.cos(6*np.pi*x)
u64=f(np.arange(64)/64);u128=f(np.arange(128)/128);o64=spec(u64,Wk,m);o128=spec(u128,Wk,m);print('max diff on shared points',abs(o64-o128[::2]).max())
print("== R divergence TD with function approx (Tsitsiklis-Van Roy): theta, 2theta")
for gam in (0.4,0.6,0.99):
    th=1.0;a=0.1
    for _ in range(50): th=th+a*(gam*2*th-th)*1.0
    print('gamma',gam,'theta after 50 updates',th,' factor',1+a*(2*gam-1))
