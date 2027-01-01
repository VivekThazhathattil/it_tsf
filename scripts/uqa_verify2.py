import numpy as np
from scipy.special import ellipj, ellipk
rng=np.random.default_rng(2)
# Q6 extra
r=3.9;x=0.3;N=100000;xs=np.empty(N)
for i in range(N):xs[i]=x;x=r*x*(1-x)
ln=np.log(np.abs(r*(1-2*xs)))
for w in [1,3,5,10,50,200]:
    loc=np.convolve(ln,np.ones(w)/w,'valid');print('window',w,'frac<0',round((loc<0).mean(),3),'min',round(loc.min(),2),'max',round(loc.max(),2))
# Q7
B=rng.normal(size=(6,6));S=B+B.T;ev=np.linalg.eigvalsh(S);l=np.sort(np.abs(ev))[::-1];print('sym eig',ev,'ratio',l[1]/l[0])
v=rng.normal(size=6);errs=[]
w_,V=np.linalg.eigh(S);i=np.argmax(abs(w_));u=V[:,i]
for k in range(41):
    if k%10==0:errs.append(1-abs(u@v)/np.linalg.norm(v))
    v=S@v;v/=np.linalg.norm(v)
print('angle-deficit',errs, 'rate^k at 10,20,30,40',[(l[1]/l[0])**(2*k) for k in (0,10,20,30,40)])
# unnormalised growth
v=rng.normal(size=6)
for k in range(10):v=S@v
print('unnormalised norm after 10',np.linalg.norm(v),'lam1^10',l[0]**10)
# Q9 sn maps rectangle to upper half plane (mpmath)
import mpmath as mp
m=0.5;K=mp.ellipk(m);Kp=mp.ellipk(1-m)
sn=lambda z:mp.ellipfun('sn',z,m=m)
pts={'bottom':[sn(x) for x in np.linspace(-float(K),float(K),5)],'right':[sn(float(K)+1j*y) for y in np.linspace(0,float(Kp),5)],'top':[sn(x+1j*float(Kp)) for x in np.linspace(-float(K),float(K),5)],'interior':[sn(-0.7+0.9j),sn(0.3+0.5j)]}
for k,v in pts.items():print(k,[mp.nstr(z,5) for z in v])
print('K',K,'Kp',Kp,'corner sn(K+iK\')',mp.nstr(sn(float(K)+1j*float(Kp)),5),'1/sqrt m',1/np.sqrt(m))
# Q10
m=0.5;K=ellipk(m);Kp=ellipk(1-m);q=np.exp(-np.pi*Kp/K)
u=np.linspace(0,4*K,200001)[:-1];sn=ellipj(u,m)[0];cn=ellipj(u,m)[1]
for nn in range(4):
    coef=2*np.mean(sn*np.sin((2*nn+1)*np.pi*u/(2*K)))
    pred=2*np.pi/(np.sqrt(m)*K)*q**(nn+.5)/(1-q**(2*nn+1))
    print('sn sine coeff',2*nn+1,coef,pred)
print('q',q,'cos coeffs of sn',[round(2*np.mean(sn*np.cos(j*np.pi*u/(2*K))),8) for j in range(1,5)])
tot=np.mean(sn**2);part=sum((2*np.mean(sn*np.sin((2*nn+1)*np.pi*u/(2*K))))**2/2 for nn in range(8));print('energy frac in first 3 harmonics',sum((2*np.mean(sn*np.sin((2*nn+1)*np.pi*u/(2*K))))**2/2 for nn in range(3))/tot)
# gram of sn(n x*) rescaled copies: sn(n u) over period 4K/n? use u in [0,4K], sn(j u)
G=np.array([[np.mean(ellipj(a*u,m)[0]*ellipj(b*u,m)[0]) for b in (1,2,3)] for a in (1,2,3)]);print('Gram sn(ju):\n',np.round(G,4))
G=np.array([[np.mean(ellipj(a*u,m)[0]*ellipj(b*u,m)[0]) for b in (1,3,5)] for a in (1,3,5)]);print('Gram sn(ju) odd:\n',np.round(G,4))
for mm in [0.5,0.9,0.99]:
    K=ellipk(mm);u=np.linspace(0,4*K,100000,endpoint=False);s=ellipj(u,mm)[0];F=np.fft.rfft(s)/len(u)
    a=np.abs(F[1:40])*2;print('m',mm,'ratio |c3|/|c1|',a[2]/a[0],'harmonics needed for 99.99% energy',np.searchsorted(np.cumsum(a**2/2)/np.mean(s**2),0.9999)+1)
