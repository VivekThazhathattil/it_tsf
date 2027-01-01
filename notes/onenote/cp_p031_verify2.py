import numpy as np
from scipy.linalg import solve_banded
np.set_printoptions(precision=5,suppress=True,linewidth=150)
# P690 : heat conduction, D=1
D=1.0
def exact(x,t,M=2000):
    m=np.arange(1,M+1)[:,None]
    return 100-np.sum(400/((2*m-1)*np.pi)*np.sin((2*m-1)*np.pi*x[None,:])*np.exp(-D*(2*m-1)**2*np.pi**2*t),axis=0)
def ftcs(dx,s,tend):
    x=np.arange(0,1+dx/2,dx);T=np.zeros_like(x);T[0]=T[-1]=100
    dt=s*dx**2/D;n=int(round(tend/dt))
    for _ in range(n):
        T[1:-1]=T[1:-1]+s*(T[2:]-2*T[1:-1]+T[:-2])
    return x,T,n*dt
print('--FTCS stability, dx=0.05, t_end=0.5 (20x... )')
for s in [0.5,0.6]:
    for tend in [0.01,0.05,0.2]:
        x,T,t=ftcs(0.05,s,tend)
        e=exact(x,t)
        print('s',s,'t',round(t,4),'max|T|',np.abs(T).max().round(2),'min T',T.min().round(2),'max err',np.abs(T-e).max().round(3))
# growth of the sawtooth in s=0.6 : amplification factor of highest mode 1-4s
print('1-4s',1-4*0.5,1-4*0.6)
# convergence test at x=0.5, explicit s=0.25 and Crank-Nicolson; time t=0.1
def cn(dx,dt,tend):
    x=np.arange(0,1+dx/2,dx);N=len(x)-2;s=D*dt/dx**2
    T=np.zeros(N+2);T[0]=T[-1]=100
    ab=np.zeros((3,N));ab[0,1:]=-s/2;ab[1]=1+s;ab[2,:-1]=-s/2
    n=int(round(tend/dt))
    for _ in range(n):
        rhs=T[1:-1]+s/2*(T[2:]-2*T[1:-1]+T[:-2]);rhs[0]+=s/2*100;rhs[-1]+=s/2*100
        T[1:-1]=solve_banded((1,1),ab,rhs)
    return x,T
def btcs(dx,dt,tend):
    x=np.arange(0,1+dx/2,dx);N=len(x)-2;s=D*dt/dx**2
    T=np.zeros(N+2);T[0]=T[-1]=100
    ab=np.zeros((3,N));ab[0,1:]=-s;ab[1]=1+2*s;ab[2,:-1]=-s
    n=int(round(tend/dt))
    for _ in range(n):
        rhs=T[1:-1].copy();rhs[0]+=s*100;rhs[-1]+=s*100
        T[1:-1]=solve_banded((1,1),ab,rhs)
    return x,T
tend=0.1;ex=exact(np.array([0.5]),tend)[0];print('exact T(0.5,0.1)',ex)
print('--explicit s=0.25 (dt=0.25dx^2)')
prev=None
for dx in [0.1,0.05,0.025,0.0125]:
    x,T,t=ftcs(dx,0.25,tend);e=abs(T[len(T)//2]-ex)
    print('dx',dx,'T(.5)',T[len(T)//2].round(6),'err',e,'rate',None if prev is None else np.log2(prev/e));prev=e
print('--BTCS dt=dx (first order in time, 2nd space)')
prev=None
for dx in [0.1,0.05,0.025,0.0125]:
    x,T=btcs(dx,dx*0.1,tend);e=abs(T[len(T)//2]-ex)
    print('dx',dx,'dt',dx*0.1,'T(.5)',T[len(T)//2].round(6),'err',e,'rate',None if prev is None else np.log2(prev/e));prev=e
print('--CN dt=dx*0.1')
prev=None
for dx in [0.1,0.05,0.025,0.0125]:
    x,T=cn(dx,dx*0.1,tend);e=abs(T[len(T)//2]-ex)
    print('dx',dx,'T(.5)',T[len(T)//2].round(6),'err',e,'rate',None if prev is None else np.log2(prev/e));prev=e
# P689 von Neumann
th=np.linspace(0,np.pi,1001)
for s in [0.1,1,10,1000]:
    G=1/(1+4*s*np.sin(th/2)**2);print('BTCS s',s,'max|G|',np.abs(G).max(),'min',G.min())
# P692 convection diffusion
print('--P692')
def cd(Pe,N,scheme):
    h=1/N;A=np.zeros((N-1,N-1));b=np.zeros(N-1)
    for j in range(1,N):
        if scheme=='c': lo=-Pe/(2*h)-1/h**2;di=2/h**2;up=Pe/(2*h)-1/h**2
        else: lo=-Pe/h-1/h**2;di=Pe/h+2/h**2;up=-1/h**2
        # equation: -(T_{j+1}-2T_j+T_{j-1})/h^2 + Pe*(conv) =0  -> coefficients on (T_{j-1},T_j,T_{j+1})
        if scheme=='c': lo=-1/h**2-Pe/(2*h);di=2/h**2;up=-1/h**2+Pe/(2*h)
        else: lo=-1/h**2-Pe/h;di=2/h**2+Pe/h;up=-1/h**2
        A[j-1,j-1]=di
        if j>1:A[j-1,j-2]=lo
        if j<N-1:A[j-1,j]=up
        else:b[j-1]-=up*1.0
    T=np.concatenate([[0],np.linalg.solve(A,b),[1]]);return np.linspace(0,1,N+1),T
for Pe in [10,50]:
    ex=lambda x:(np.exp(Pe*x)-1)/(np.exp(Pe)-1) if Pe<500 else None
    for N in [5,10,20,100]:
        out=[]
        for sch in 'cu':
            x,T=cd(Pe,N,sch);out.append((sch,np.abs(T-ex(x)).max().round(4),T.min().round(3),T.max().round(3)))
        print('Pe',Pe,'N',N,'cell Pe',Pe/N,out)
x,T=cd(50,10,'c');print('centered Pe=50 N=10',T);x,T=cd(50,10,'u');print('upwind',T);print('exact',(np.exp(50*x)-1)/(np.exp(50)-1))
x,T=cd(50,100,'u');e=(np.exp(50*x)-1)/(np.exp(50)-1);print('upwind N=100 err',np.abs(T-e).max(), 'at x=.9,.95,.98', np.interp([.9,.95,.98],x,T), np.interp([.9,.95,.98],x,e))
