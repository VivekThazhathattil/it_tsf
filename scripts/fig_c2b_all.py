"""Figures for batch c2b (OneNote compre_2 pages 25-48). Prints every number quoted in notes/onenote/c2b.tex."""
import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,figstyle as fs,matplotlib.pyplot as plt
from matplotlib.patches import Circle
from scipy.integrate import solve_ivp,quad
C,LS=fs.C,fs.LS
# ---------- ch24 heat equation
L,al=1.,0.01;x=np.linspace(0,L,401)
def uh(x,t,N=400):
    n=np.arange(1,N,2)[:,None];return (8*L**2/(n**3*np.pi**3)*np.sin(n*np.pi*x/L)*np.exp(-al*(n*np.pi/L)**2*t)).sum(0)
print('heat: u(0.5,t)',[(t,round(float(uh(np.array([.5]),t)[0]),5)) for t in (0,5,10,20,50)],'check f(.5)=',0.25,'tau1=',L**2/(np.pi**2*al))
fig,(a,b)=plt.subplots(1,2,figsize=(7.6,3.2))
for i,t in enumerate((0,2,5,10,20,40)):a.plot(x,uh(x,t),color=list(C.values())[i%6],ls=LS[i%6],label=f'$t={t}$ s')
a.set_xlabel('$x$ (m)');a.set_ylabel('$u$ (K)');a.legend(fontsize=7,loc='upper right')
tt=np.linspace(0,60,300);b.semilogy(tt,[uh(np.array([.5]),t)[0] for t in tt],'k',label='full series')
b.semilogy(tt,8/np.pi**3*np.exp(-al*np.pi**2*tt),'r--',label='$n=1$ only');b.set_xlabel('$t$ (s)');b.set_ylabel('$u(L/2,t)$ (K)');b.legend(fontsize=8);b.set_ylim(1e-3,0.4)
fig.tight_layout();fs.save(fig,'ch24_c2b_heat',params=dict(L=L,alpha=al,f='x(L-x)'))
# ---------- ch25 d'Alembert
c=1.;xx=np.linspace(-6,6,1201)
f=lambda s:np.exp(-s**2);F=lambda s:np.where(abs(s)<=1,1.,0.)
G=lambda s:np.clip(s,-1,1)  # integral of g=1 on |s|<1 from -inf
fig,(a,b)=plt.subplots(1,2,figsize=(7.6,3.2))
for i,t in enumerate((0,1,2,3)):
    a.plot(xx,.5*(f(xx+c*t)+f(xx-c*t)),color=list(C.values())[i],ls=LS[i],label=f'$ct={t}$')
    b.plot(xx,(G(xx+c*t)-G(xx-c*t))/(2*c),color=list(C.values())[i],ls=LS[i],label=f'$ct={t}$')
a.set_xlabel('$x$');a.set_ylabel('$u$');a.legend(fontsize=7);b.set_xlabel('$x$');b.set_ylabel('$u$');b.legend(fontsize=7)
fig.tight_layout();fs.save(fig,'ch25_c2b_dalembert',params=dict(c=c))
print("dAlembert: pulse peak at ct=3:",.5*f(0.),"; g-case u(0,t>=1)=",(G(0+c*2.)-G(0-c*2.))/(2*c))
# ---------- ch23 Lorenz
sg,rr,bb=10.,28.,8/3
lor=lambda t,s,r=rr:[sg*(s[1]-s[0]),s[0]*(r-s[2])-s[1],s[0]*s[1]-bb*s[2]]
s0=solve_ivp(lor,(0,50),[1,1,1],rtol=1e-10,atol=1e-12).y[:,-1]
# Benettin
d0=1e-8;a_=s0.copy();b_=s0+np.array([d0,0,0]);acc=0;T=0;tau=0.5;n=8000
for i in range(n):
    a_=solve_ivp(lor,(0,tau),a_,rtol=1e-10,atol=1e-12).y[:,-1];b_=solve_ivp(lor,(0,tau),b_,rtol=1e-10,atol=1e-12).y[:,-1]
    d=np.linalg.norm(b_-a_);acc+=np.log(d/d0);b_=a_+(b_-a_)*d0/d
lam=acc/(n*tau);print('Lorenz lambda1=',lam)
sa=solve_ivp(lor,(0,40),s0,rtol=1e-12,atol=1e-14,dense_output=True);sb=solve_ivp(lor,(0,40),s0+[1e-8,0,0],rtol=1e-12,atol=1e-14,dense_output=True)
tt=np.linspace(0,40,800);dd=np.linalg.norm(sa.sol(tt)-sb.sol(tt),axis=0)
fig,a=plt.subplots(figsize=(5.2,3.3));a.semilogy(tt,dd,'k',label='two Lorenz trajectories');a.semilogy(tt,1e-8*np.exp(lam*tt),'r--',label=f'$\\delta_0e^{{\\lambda t}}$, $\\lambda={lam:.2f}$')
a.set_xlabel('time $t$ (Lorenz units)');a.set_ylabel('separation $\\|\\delta\\mathbf{x}\\|$');a.legend(fontsize=8,loc='lower right');a.set_ylim(1e-9,1e2)
fig.tight_layout();fs.save(fig,'ch23_c2b_lorenz',params=dict(sigma=sg,r=rr,b=bb,delta0=1e-8,lam=lam))
print('predictability T(1e-8->1)=',np.log(1e8)/lam,' T(1e-6->1)=',np.log(1e6)/lam)
x=1/3;ls_=[];xl=0.3
for i in range(10**6):
    ls_.append(np.log(abs(4*(1-2*xl))));xl=4*xl*(1-xl)
print('logistic r=4 lambda numeric(float, indicative)=',np.mean(ls_[:100000]),'exact ln2=',np.log(2))
# ---------- ch27 Hopf fork
mu=np.linspace(-0.2,0.3,51);z=np.full(mu.shape,0.05+0j);dt=0.02
def rhs(z):return (mu+1j)*z-np.abs(z)**2*z
nst=int(1500/dt);rec=int(2*np.pi/dt)+5;xs=np.zeros((rec,len(mu)))
for i in range(nst):
    k1=rhs(z);k2=rhs(z+dt/2*k1);k3=rhs(z+dt/2*k2);k4=rhs(z+dt*k3);z=z+dt/6*(k1+2*k2+2*k3+k4)
    if i>=nst-rec:xs[i-(nst-rec)]=z.real
xmax,xmin=xs.max(0),xs.min(0)
z1=np.array([0.01+0j]);m1=0.04;ts=[];zz=[]
for i in range(int(300/dt)):
    if i%25==0:ts.append(i*dt);zz.append(z1[0].real)
    k=lambda z:(m1+1j)*z-abs(z)**2*z;a1=k(z1);a2=k(z1+dt/2*a1);a3=k(z1+dt/2*a2);a4=k(z1+dt*a3);z1=z1+dt/6*(a1+2*a2+2*a3+a4)
print('Hopf: |z| at t=300, mu=0.04:',abs(z1[0]),'sqrt(mu)=',np.sqrt(m1))
fig,(a,b)=plt.subplots(1,2,figsize=(7.6,3.2))
a.plot(ts,zz,'k');a.plot([0,300],[.2,.2],'r--');a.plot([0,300],[-.2,-.2],'r--');a.set_xlabel('time $t$');a.set_ylabel('$x=\\mathrm{Re}\\,z$');
mp=mu>0;b.plot(mu[mp],xmax[mp],'k-');b.plot(mu[mp],xmin[mp],'k-');b.plot(mu[mp],np.sqrt(mu[mp]),'r--',label='$\\pm\\sqrt{\\mu}$');b.plot(mu[mp],-np.sqrt(mu[mp]),'r--')
b.plot(mu[~mp],np.zeros((~mp).sum()),'b-',label='stable steady state');b.plot(mu[mp],0*mu[mp],'b:',label='unstable steady state')
b.set_xlabel('control parameter $\\mu$');b.set_ylabel('extremes of $x(t)$');b.legend(fontsize=7,loc='upper left')
fig.tight_layout();fs.save(fig,'ch27_c2b_hopf',params=dict(model='dz/dt=(mu+i)z-|z|^2 z'))
