import numpy as np
from scipy.stats import binom, norm
from scipy.special import gammaln, logsumexp
h=lambda p:-p*np.log2(p)-(1-p)*np.log2(1-p)
H=lambda p:-sum(x*np.log2(x) for x in p if x>0)
d=0.11;C=1-h(d);print('h(.11)',h(d),'C',C)
# Q1047 weak vs strong converse bounds, BSC(0.11), R=0.6
def strongPc(n,R):
    best=1
    for k0 in range(0,int(n*d)+1):
        pw=binom.cdf(k0-1,n,d)  # Pr[W<k0]
        lg=n*np.log(2)+k0*np.log(d)+(n-k0)*np.log(1-d)-n*R*np.log(2)
        best=min(best,pw+np.exp(min(lg,0)))
    return best
for n in (100,1000,5000):
    R=0.6;print('n',n,'weak Pe>=',1-C/R-1/(n*R),'strong Pc<=',strongPc(n,R))
# Q1050
print('RD Bern(1/2) D=.11',1-h(.11))
P=N=1.;print('GMAC',.5*np.log2(1+P/N),.5*np.log2(1+2*P/N))
# Q1051
from scipy.stats import binom as b
for n in range(1,400,2):
    pe=b.sf(n//2,n,d)
    if pe<=1e-5: print('rep n',n,'rate',1/n,'Pe',pe);break
R=.5;print('EbN0 dB gaussian input R=1/2',10*np.log10((2**(2*R)-1)/(2*R)))
# Q1053 simulation
rng=np.random.default_rng(1)
n,M=20,256
errs=[];dm=[]
for t in range(200):
    cb=rng.integers(0,2,(M,n),dtype=np.int8)
    D=(cb[:,None,:]!=cb[None,:,:]).sum(2);np.fill_diagonal(D,99);dm.append(D.min())
    ne=0;T=400
    for _ in range(T):
        m=rng.integers(M);y=cb[m]^(rng.random(n)<d)
        dist=(cb!=y).sum(1);mn=dist.min();c=np.flatnonzero(dist==mn)
        if rng.choice(c)!=m:ne+=1
    errs.append(ne/T)
errs=np.array(errs);print('Q1053 mean Pe',errs.mean(),'min',errs.min(),'max',errs.max(),'mean dmin',np.mean(dm),'frac<mean',(errs<errs.mean()).mean())
# Q1057 finite blocklength normal approx
V=d*(1-d)*np.log2((1-d)/d)**2
for n in (100,1000,10000):
    print('n',n,'R approx',C-np.sqrt(V/n)*norm.isf(1e-3)+np.log2(n)/(2*n))
print('V',V)
# Q1058
for Mq in (0.01,0.1,1,10):
    Mm=10**6;q=Mq/Mm;print('Mq',Mq,'exact',1-(1-q)**Mm)
# Q1059 (reuse)  Q1060
print('2^400',2.0**400,'bits table',2.0**400*1000)
# Q1061 DE (3,6) BEC
def conv(e):
    x=e
    for _ in range(20000):x=e*(1-(1-x)**5)**2
    return x<1e-9
lo,hi=0.3,0.5
for _ in range(40):
    m=(lo+hi)/2
    if conv(m):lo=m
    else:hi=m
print('thr',lo)
# Q1063
W=np.array([[1/3,1/6,1/2],[1/3,1/2,1/6]]);print('weakly sym C',np.log2(3)-H(W[0]),H(W[0]))
# Z channel
def BA(W,it=5000):
    p=np.ones(W.shape[0])/W.shape[0]
    for _ in range(it):
        q=p@W;dd=np.array([sum(W[x,y]*np.log2(W[x,y]/q[y]) for y in range(W.shape[1]) if W[x,y]>0) for x in range(W.shape[0])])
        p=p*2**dd;p/=p.sum()
    q=p@W;I=sum(p[x]*W[x,y]*np.log2(W[x,y]/q[y]) for x in range(W.shape[0]) for y in range(W.shape[1]) if W[x,y]>0);return I,p
Z=np.array([[1,0],[.5,.5]]);print('Z',BA(Z),np.log2(1.25))
u=np.array([.5,.5]);q=u@Z;print('Z uniform',sum(u[x]*Z[x,y]*np.log2(Z[x,y]/q[y]) for x in range(2) for y in range(2) if Z[x,y]>0))
for e in (0.2,1/3):
    B=np.array([[1-e,0,e],[0,1-e,e]]);print('BEC',e,B.sum(0),BA(B)[0],1-e)
print('BSC',BA(np.array([[.89,.11],[.11,.89]])))
# Q1067
r=[.5,.25,.125,.125];Wc=np.array([np.roll(r,i) for i in range(4)]);print('circ C',2-H(r),BA(Wc)[0])
Wp=Wc.copy();Wp[0]=[.7,.1,.1,.1];print('perturbed',BA(Wp))
# Q1070
Q=lambda x:norm.sf(x)
for dB in (4,6,8):
    g=10**(dB/10);print('EbN0',dB,'p',Q(np.sqrt(2*g)),'C',1-h(Q(np.sqrt(2*g))))
# BPSK hard decision rate 1/2: Es/N0=EbN0/2
for dB in (2,):
    g=10**(dB/10)*.5;p=Q(np.sqrt(2*g));print('rate1/2 Eb/N0 2dB p',p,'C',1-h(p))
