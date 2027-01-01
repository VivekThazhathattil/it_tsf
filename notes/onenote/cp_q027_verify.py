import numpy as np
th=np.linspace(-np.pi,np.pi,2001)
def mx(G): return np.abs(G).max()
for r in [0.5,1,1.01]:
    up=1-r*(1-np.exp(-1j*th)); lf=np.cos(th)-1j*r*np.sin(th)
    lw=1-1j*r*np.sin(th)-r**2*(1-np.cos(th)); ft=1-1j*r*np.sin(th)
    print(r,mx(up),mx(lf),mx(lw),mx(ft))
    assert np.allclose(abs(lw)**2,1-4*r**2*(1-r**2)*np.sin(th/2)**4)
    assert np.allclose(abs(up)**2,1-2*r*(1-r)*(1-np.cos(th)))
for r in [0.4,0.5,0.51]:
    G=1-4*r*np.sin(th/2)**2; print('heat',r,mx(G))
for r in [1,10,100]:
    mu=2*r*np.sin(th/2)**2; print('CN',r,mx((1-mu)/(1+mu)),((1-mu)/(1+mu)).min())
for rx,ry in [(0.25,0.25),(0.26,0.25)]:
    a,b=np.meshgrid(th,th); print('2Dheat',rx+ry,mx(1-4*rx*np.sin(a/2)**2-4*ry*np.sin(b/2)**2))
for rx,ry in [(0.5,0.5),(0.55,0.5)]:
    print('2Dup',rx+ry,mx(1-rx*(1-np.exp(-1j*a))-ry*(1-np.exp(-1j*b))))
# leapfrog
for r in [0.9,1.0,1.1]:
    A=1-2*r**2*np.sin(th/2)**2
    m=0
    for A_ in A:
        m=max(m,np.abs(np.roots([1,-2*A_,1])).max())
    print('leap',r,m)
# system upwind
c=1;rho0=1;A=np.array([[0,rho0],[c**2/rho0,0]])
for r in [0.5]:
    m1=max(np.abs(np.linalg.eigvals(np.eye(2)-r*A*(1-np.exp(-1j*t)))).max() for t in th)
    Ap=np.array([[.5,.5],[.5,.5]])*c;Am=np.array([[-.5,.5],[.5,-.5]])*c  # A=Ap+Am (rho0=1,c=1): eigen +c,-c
    assert np.allclose(Ap+Am,A)
    m2=max(np.abs(np.linalg.eigvals(np.eye(2)-r*Ap*(1-np.exp(-1j*t))-r*Am*(np.exp(1j*t)-1))).max() for t in th)
    print('system naive',m1,'split',m2)
# heat matrix eigenvalues Dirichlet N interior
N=10;r=0.3;Q=np.diag((1-2*r)*np.ones(N))+np.diag(r*np.ones(N-1),1)+np.diag(r*np.ones(N-1),-1)
ev=np.sort(np.linalg.eigvalsh(Q));k=np.arange(1,N+1);print(np.allclose(ev,np.sort(1-4*r*np.sin(k*np.pi/(2*(N+1)))**2)))
# LW phase: arg G vs exact
r=0.5;h=0.1;t2=np.array([0.2,0.4]);G=1-1j*r*np.sin(t2)-r**2*(1-np.cos(t2))
ph=-np.angle(G)/(r*t2)  # numerical/exact speed
print(ph,1-(1-r**2)*t2**2/6)
