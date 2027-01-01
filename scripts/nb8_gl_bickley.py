"""Numbers for nb8: (1) linear complex Ginzburg-Landau global modes, (2) Bickley jet sinuous/varicose Rayleigh growth rates, (3) Burgers triad signs."""
import numpy as np, scipy.linalg as sl
from scipy.special import jv
# (1) A_t = mu(x) A - v A_x + g A_xx, mu = mu0 - mu2 x^2/2, A=0 at +-X
def gl(mu0,mu2,v=1.0,g=1+0.5j,X=40.,N=700):
    x=np.linspace(-X,X,N+2)[1:-1]; h=x[1]-x[0]
    D1=(np.diag(np.ones(N-1),1)-np.diag(np.ones(N-1),-1))/(2*h); D2=(np.diag(np.ones(N-1),1)-2*np.eye(N)+np.diag(np.ones(N-1),-1))/h**2
    M=np.diag(mu0-mu2*x**2/2)-v*D1+g*D2; w,V=np.linalg.eig(M); i=np.argmax(w.real); return w[i],x,V[:,i]
v=1.0;g=1+0.5j;mu2=0.02
print('GL: local absolute threshold mu_c=Re(v^2/4g)?',(v**2/(4*g)))
for mu0 in (0.1,0.2,0.3,0.4,0.5,0.6):
    s,x,a=gl(mu0,mu2); th=mu0-v**2/(4*g)-np.sqrt(g*mu2/2)
    print('mu0=%.2f numerical s0=%.4f%+.4fi  theory %.4f%+.4fi  peak |A| at x=%.2f'%(mu0,s.real,s.imag,th.real,th.imag,x[np.argmax(abs(a))]))
# (2) Bickley jet U=sech^2 y, Rayleigh: (U-c)(phi''-a^2 phi)-U'' phi=0 -> (U D2 -U'' - a^2 U) phi = c (D2 - a^2) phi
def bick(alpha,parity,L=12.,N=500):
    y=np.linspace(0,L,N+1); h=y[1]-y[0]; yi=y[1:-1] if parity=='odd' else y[:-1]  # unknowns
    # use full grid -L..L instead for simplicity
    yy=np.linspace(-L,L,2*N+1)[1:-1]; hh=yy[1]-yy[0]; n=len(yy)
    D2=(np.diag(np.ones(n-1),1)-2*np.eye(n)+np.diag(np.ones(n-1),-1))/hh**2
    U=1/np.cosh(yy)**2; Upp=U*(4*np.tanh(yy)**2-2*(1/np.cosh(yy)**2)) # (sech^2)''=4 sech^2 tanh^2 -2 sech^4
    A=np.diag(U)@D2-np.diag(Upp)-alpha**2*np.diag(U); B=D2-alpha**2*np.eye(n)
    w,V=sl.eig(A,B); ok=np.isfinite(w); w=w[ok];V=V[:,ok]
    best=(0,None)
    for c,vv in zip(w,V.T):
        if c.imag>best[0]*1.0000001 and c.imag>1e-6:
            mid=n//2; ph=vv/ vv[np.argmax(abs(vv))]; par=np.linalg.norm(ph+ph[::-1])<np.linalg.norm(ph-ph[::-1])  # even phi
            if (parity=='odd')==par: best=(c.imag,c)
    return best[0]*alpha
al=np.linspace(0.1,1.3,25)
for par,name in (('even','sinuous (phi even)'),('odd','varicose (phi odd)')):
    s=np.array([bick(a,par,L=10.,N=120) for a in al]); i=np.argmax(s); print('Bickley',name,'max sigma=%.4f at alpha=%.3f'%(s[i],al[i]),' (sigma=alpha*c_i, U0=b=1)')
# (3) Burgers triads
t=0.8; n=np.arange(1,60); a=(-1.0)**(n+1)*2*jv(n,n*t)/(n*t); rng=np.random.default_rng(0)
def triads(c):
    fw=rv=0.
    for p in range(1,25):
        for q in range(p,25):
            k=p+q; m=2 if p!=q else 1; gk=np.real(np.conj(c[k])*(-1j*k/2)*m*c[p]*c[q])*2
            if gk>0: fw+=gk
            else: rv-=gk
    return fw,rv
c={k:a[k-1]/(2j) for k in range(1,60)}; print('coherent sawtooth t=0.8 (forward,reverse)',triads(c))
R=np.array([triads({k:abs(a[k-1])/2*np.exp(2j*np.pi*rng.random()) for k in range(1,60)}) for _ in range(200)]); print('random phases mean (fw,rv)',R.mean(0),'rev share',R[:,1].mean()/R.sum(1).mean())
# pipe flow rate midpoint sum
r=(np.arange(4)+0.5)/4; print('pipe Q midpoint N=4',2*np.pi*np.sum(r*(1-r**2))/4,'exact',np.pi/2)
