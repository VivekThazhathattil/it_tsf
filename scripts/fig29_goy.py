"""GOY shell model of turbulence: simulation, flux, structure-function exponents (ch29)."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt, time
N=16; lam=2.; eps_g=0.5; nu=2e-5; k0=1.; kn=k0*lam**np.arange(N); f=np.zeros(N,complex); f[0]=0.05*(1+1j)
dt=4e-3; T=2400.; nst=int(T/dt)
def nl(u):
    p=np.concatenate([[0,0],u,[0,0]]).conj()   # padded conj: p[j+2]=conj u_j
    um1=p[1:N+1];um2=p[0:N];up1=p[3:N+3];up2=p[4:N+4]
    return 1j*kn*(up1*up2-(eps_g/lam)*um1*up1-((1-eps_g)/lam**2)*um2*um1)+f
Ei=np.exp(-nu*kn**2*dt/2); Ei2=Ei**2
rng=np.random.default_rng(0); u=(rng.standard_normal(N)+1j*rng.standard_normal(N))*kn**(-1/3)*1e-2*(kn<200)
t0=time.time(); acc={p:np.zeros(N) for p in (1,2,3,4,5,6,7,8)}; flux=np.zeros(N); nacc=0; Eh=np.zeros(N); ts=[];E_t=[]; fl_s=np.zeros(N)
for i in range(nst):
    a=nl(u); b=nl(Ei*(u+dt/2*a)); c=nl(Ei*u+dt/2*b); d=nl(Ei2*u+dt*Ei*c)
    u=Ei2*u+dt/6*(Ei2*a+2*Ei*(b+c)+d)
    if i%50==0:
        E_t.append((abs(u)**2).sum()/2)
        if i*dt>200:
            aa=abs(u)
            for p in acc: acc[p]+=aa**p
            Eh+=aa**2/2; nacc+=1
            # energy flux Pi_n = k_{n+1}Im[u_n u_{n+1} u_{n+2} + (1-eps)/lam u_{n-1} u_n u_{n+1}] (sign conv. check numerically: Pi_n -> eps in inertial range)
            p_=np.concatenate([[0,0],u,[0,0]])
            un,un1,un2,um1=p_[2:N+2],p_[3:N+3],p_[4:N+4],p_[1:N+1]
            fl_s+=-kn*np.imag(un*un1*un2+((1-eps_g)/lam)*um1*un*un1)*lam   # candidate sign
    if i%100000==0: print(i,nst,time.time()-t0,abs(u[:3]),flush=True)
S={p:acc[p]/nacc for p in acc}; Pi=fl_s/nacc
print('Pi_n (candidate):',np.round(Pi,4)); print('E_n k^(2/3)... slope check')
# sanity: mean power injection
inj=None
np.savez('C:/Users/tvivek/it_tsf/notes/ch29_goy.npz',kn=kn,**{f'S{p}':S[p] for p in S},Pi=Pi,Eh=Eh/nacc,Et=np.array(E_t))
