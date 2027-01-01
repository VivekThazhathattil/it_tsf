import numpy as np
s_,b_=10.,8/3
def F(u,r): x,y,z=u; return np.array([s_*(y-x),x*(r-z)-y,x*y-b_*z])
def step(u,r,dt):
    k1=F(u,r);k2=F(u+dt/2*k1,r);k3=F(u+dt/2*k2,r);k4=F(u+dt*k3,r); return u+dt/6*(k1+2*k2+2*k3+k4)

def Jx(u,r): x,y,z=u; return np.array([[-s_,s_,0],[r-z,-1,-x],[y,x,-b_]])
def Fr(u): return np.array([0,u[0],0.])
dt=0.01
def stepT(u,du,r,dr):
    # exact discrete tangent of the RK4 step (forward-mode AD by hand), du = dstate, dr = dparameter
    k1=F(u,r); d1=Jx(u,r)@du+dr*Fr(u)
    u2=u+dt/2*k1; du2=du+dt/2*d1; k2=F(u2,r); d2=Jx(u2,r)@du2+dr*Fr(u2)
    u3=u+dt/2*k2; du3=du+dt/2*d2; k3=F(u3,r); d3=Jx(u3,r)@du3+dr*Fr(u3)
    u4=u+dt*k3; du4=du+dt*d3; k4=F(u4,r); d4=Jx(u4,r)@du4+dr*Fr(u4)
    return u+dt/6*(k1+2*k2+2*k3+k4), du+dt/6*(d1+2*d2+2*d3+d4)
def run(u0,r,T,du0=(0,0,0),dr=0.):
    u=np.array(u0,float); du=np.array(du0,float); S=0; dS=0
    for i in range(int(round(T/dt))): u,du=stepT(u,du,r,dr); S+=u[2]; dS+=du[2]
    return u,du,S*dt/T,dS*dt/T
u=np.array([1.,1.,1.])
for i in range(2000): u=step(u,28.,dt)
u0=u.copy(); print('start',u0)
for T in (2,5,10,15,20,30):
    _,du,_,_=run(u0,28.,T,du0=[1,0,0]); ad=du[0]
    out=[]
    for e in (1e-4,1e-7,1e-10):
        fp=run(u0+[e,0,0],28.,T)[0][0]; fm=run(u0-[e,0,0],28.,T)[0][0]; out.append((fp-fm)/(2*e))
    print('T=%2d  AD %.4e  FD(1e-4,1e-7,1e-10): %s'%(T,ad,' '.join('%.4e'%o for o in out)))
starts=[]; uu=u0.copy()
for k in range(20):
    for i in range(300): uu=step(uu,28.,dt)
    starts.append(uu.copy())
for T in (5,20,100,400):
    vals=[run(s0,28.,T,dr=1.)[3] for s0 in starts[:10]]
    print('T=%3d  d<z>_T/drho over 10 initial states: mean %.3g  std %.3g  min %.3g max %.3g'%(T,np.mean(vals),np.std(vals),np.min(vals),np.max(vals)))
def meanz(r,T=1000,s0=u0):
    uu=s0.copy(); S=0
    for i in range(int(T/dt)): uu=step(uu,r,dt); S+=uu[2]
    return S*dt/T
print('finite-diff of long-time mean z (T=2000, +-1 in rho):',(meanz(29.,2000)-meanz(27.,2000))/2)
