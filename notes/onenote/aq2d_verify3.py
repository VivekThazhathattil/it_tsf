import numpy as np
np.random.seed(3)
def run(cons):
    N=400;L=2.0;dx=L/N;xg=(np.arange(N)+.5)*dx
    u=np.where(xg<0.5,1.0,0.0); dt=0.4*dx;T=0.6;n=int(round(T/dt))
    for _ in range(n):
        if cons:
            f=0.5*u**2; F=np.concatenate([[f[0]],f[:-1]]); Fr=np.concatenate([F[1:],[f[-1]]]); u=u-dt/dx*(Fr-F)
        else:
            du=np.concatenate([[0],u[1:]-u[:-1]]); u=u-dt/dx*u*du
    return xg,u
for c in (True,False):
    xg,u=run(c); pos=xg[np.where(u<0.5)[0][0]]; print('cons' if c else 'nonc','first x with u<.5',pos,'sum u dx',u.sum()*0.005,'exact pos 0.8')
# Lamb-Oseen full pressure deficit
from scipy.integrate import quad
G,nu,t=1.0,0.05,1.0
ut=lambda r:G/(2*np.pi*r)*(1-np.exp(-r**2/(4*nu*t)))
dp,_=quad(lambda r:ut(r)**2/r,1e-9,np.inf,limit=200); print('dp/rho',dp,'analytic G^2/(4pi^2)*0.5*... compare G^2/(8pi^2 rc^2)',G**2/(8*np.pi**2*(4*nu*t)))
# Lcorsin
for y in (100,1000,10000): print('y+',y,'LC/eta=(k y+)^{3/4}',(0.41*y)**0.75,'S tau_eta',(0.41*y)**-0.5)
for s in (0.2,0.1,0.05,0.02): print('S tau_eta',s,'LC/eta',s**-1.5)
# fBm level sets
def fbm(H,N=2**18):
    k=np.fft.rfftfreq(N,1.0)[1:]; amp=k**(-(2*H+1)/2); ph=np.exp(2j*np.pi*np.random.rand(len(k)))
    c=np.concatenate([[0],amp*ph]); return np.fft.irfft(c,N)
def boxdim(u,c):
    s=np.sign(u-c); cross=np.where(s[1:]!=s[:-1])[0]
    N=len(u); res=[]
    sizes=2**np.arange(3,13)
    for b in sizes:
        res.append(len(np.unique(cross//b)))
    sl=np.polyfit(np.log(sizes[:8]),np.log(res[:8]),1)[0]; return -sl
for H in (1/3,0.9):
    d=[boxdim(u,np.median(u)) for u in (fbm(H) for _ in range(5))]
    print('H',H,'level-set dim (mean of 5)',np.mean(d),'expected 1-H',1-H)
