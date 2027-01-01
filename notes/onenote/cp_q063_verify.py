import numpy as np
from scipy import optimize, stats
k=1.380649e-23
print("Q1274")
print("wifi",20e6*np.log2(1+10**2.5)/1e6,"Mb/s")
N=k*150*36e6; print("sat N W",N,"dBW",10*np.log10(N),"C",36e6*np.log2(11)/1e6,"Mb/s", "P for SNR10",10*N)
N0=k*20; print("deep N0",N0,"Cinf",1e-18/(N0*np.log(2)),"b/s")
for W in [1e2,1e3,1e4,1e6]: print(W,W*np.log2(1+1e-18/(N0*W)))
print("EbN0min dB",10*np.log10(np.log(2)))
print("Q1282")
K=np.array([[1,.8],[.8,1]]);lam=np.linalg.eigvalsh(K);print(lam)
def cap(P,lam):
    lo,hi=0,100
    for _ in range(100):
        mu=(lo+hi)/2
        if np.maximum(mu-lam,0).sum()>P: hi=mu
        else: lo=mu
    p=np.maximum(mu-lam,0); return mu,p,0.5*np.log2(1+p/lam).sum()
print(cap(2,lam),cap(2,np.ones(2)))
print("flat on colored",0.5*np.log2(1+1/lam).sum())
# direct optimisation over K_X
def f(x):
    L=np.array([[x[0],0],[x[1],x[2]]]);KX=L@L.T
    pen=max(np.trace(KX)-2,0)*1e3
    return -0.5*np.log2(np.linalg.det(KX+K)/np.linalg.det(K))+pen
r=min((optimize.minimize(f,np.random.randn(3),method='Nelder-Mead',options={'xatol':1e-9,'fatol':1e-12,'maxiter':5000}) for _ in range(10)),key=lambda r:r.fun);print("opt",-r.fun)
# whitening check
U=np.linalg.eigh(K)[1];print(np.round(U.T@K@U,6))
print("Q1283")
f1,f2=100.,4000.;fc=1000.;W=f2-f1;P=W*1.0
f=np.linspace(f1,f2,400001);Nf=1+fc/f
print("white predicted",W*np.log2(1+P/W))
Cflat=np.trapz(np.log2(1+(P/W)/Nf),f);print("flat",Cflat)
def wf(Nf,f,P):
    lo,hi=0,1e6
    for _ in range(200):
        mu=(lo+hi)/2
        if np.trapz(np.maximum(mu-Nf,0),f)>P: hi=mu
        else: lo=mu
    return mu,np.maximum(mu-Nf,0)
mu,S=wf(Nf,f,P);Cwf=np.trapz(np.log2(1+S/Nf),f);print("mu",mu,"wf",Cwf)
fmin=f[np.argmax(S>0)];print("lowest used f",fmin)
print("avg noise",np.trapz(Nf,f)/W)
print("Q1284")
for Kseg in [10,100,1000]: print(Kseg,1/np.sqrt(Kseg),10*np.log10(1+1/np.sqrt(Kseg)),10*np.log10(1-1/np.sqrt(Kseg)))
rng=np.random.default_rng(1)
for s in [0.1,0.3,0.5]:
    L=[]
    for _ in range(40):
        Nh=Nf*np.exp(s*np.random.default_rng(rng.integers(1e9)).standard_normal(1)*0+0)  # placeholder
    # smooth random error: few-Fourier-mode log error
    ls=[]
    for t in range(40):
        g=rng.standard_normal(6);err=sum(g[j]*np.cos(np.pi*(j+1)*np.linspace(0,1,f.size)+rng.uniform(0,6.28)) for j in range(6))
        err=s*err/np.sqrt(3)
        Nh=Nf*np.exp(err);_,Sh=wf(Nh,f,P)
        Sh=Sh*P/np.trapz(Sh,f)
        ls.append(Cwf-np.trapz(np.log2(1+Sh/Nf),f))
    print(s,np.mean(ls),np.mean(ls)/Cwf)
# nonstationary
def C2(Pv,n): 
    return cap(Pv,np.array(n))[2]
Pv=2.;A=[0.5,4.];B=[4.,0.5]
adapt=0.5*(cap(Pv,np.array(A))[2]+cap(Pv,np.array(B))[2])
avg=np.array([2.25,2.25]);pf=cap(Pv,avg)[1]
fixed=0.5*sum(0.5*np.log2(1+pf/np.array(n)).sum() for n in (A,B))
print("adapt",adapt,"fixed",fixed,pf,cap(Pv,np.array(A)))
print("Q1286")
snr=10;print(0.5*np.log2(1+snr),0.5*(0.5*np.log2(1+18)+0.5*np.log2(1+2)) )
print(0.5*np.log2(1+18)+0.5*np.log2(1+2),2*0.5*np.log2(11))
print("Q1291 simulate")
rng=np.random.default_rng(0);snr=3.;Pw=snr;Nn=1.;n=6;T=400000
theta=rng.uniform(-np.sqrt(3),np.sqrt(3),T)
est=np.zeros(T);err_var=[]
X=np.sqrt(Pw)*theta;Y=X+rng.standard_normal(T)*np.sqrt(Nn)
est=Y/np.sqrt(Pw);e=est-theta;err_var.append(e.var())
for k_ in range(2,n+1):
    s=np.sqrt(err_var[-1]);X=np.sqrt(Pw)*e/s;Y=X+rng.standard_normal(T)*np.sqrt(Nn)
    gain=s*np.sqrt(Pw)/(Pw+Nn)
    e=e-gain*Y;err_var.append(e.var())
print(err_var);print([ (Nn/Pw)*(1+snr)**-(k_) for k_ in range(0,n)])
print("pred",[ (1+snr)**-1*0+0 for _ in range(1)])
print("Q1294")
def Qinv(e): return stats.norm.isf(e)
snr=1.;C=0.5*np.log2(1+snr);V=snr*(snr+2)/(2*(1+snr)**2)*np.log2(np.e)**2
print(C,V)
def Rn(n,e): return C-np.sqrt(V/n)*Qinv(e)+np.log2(n)/(2*n)
for n in [100,200,500,1000]: print(n,Rn(n,1e-3),Rn(n,1e-3)/C)
nn=optimize.brentq(lambda n:n*Rn(n,1e-3)-100,50,5000);print("n for 100 bits",nn,100/C)
