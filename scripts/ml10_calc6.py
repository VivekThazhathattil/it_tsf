import numpy as np
rng=np.random.default_rng(5)
def sim(drift,sig,T,dt,x0=0.):
    n=int(T/dt); x=np.empty(n+1); x[0]=x0; w=rng.normal(size=n)*np.sqrt(dt)
    for i in range(n): x[i+1]=x[i]+drift(x[i])*dt+sig*w[i]
    return x
dt=0.01; sig=0.8
print('OU dX=-1.5 X dt + 0.8 dW')
for T in (20,200,2000):
    x=sim(lambda x:-1.5*x,sig,T,dt); dx=np.diff(x); X=x[:-1]
    th=-(X@dx)/(X@X)/dt; s2=np.sum(dx**2)/T
    print(' T=%5d theta_hat %.3f  sigma_hat %.3f'%(T,th,np.sqrt(s2)))
print('double well dX=(X-X^3)dt+0.5 dW, cubic drift regression, T=2000')
x=sim(lambda x:x-x**3,0.5,2000,dt); dx=np.diff(x); X=x[:-1]; Phi=np.c_[np.ones_like(X),X,X**2,X**3]
c=np.linalg.lstsq(Phi*dt,dx,rcond=None)[0]; print(' coeffs [1,x,x^2,x^3]',np.round(c,3),' sigma_hat',np.sqrt(np.sum((dx-Phi@c*dt)**2)/2000))
print(' number of transitions between wells:',int(np.sum(np.diff(np.sign(x))!=0)))
# coarse time step bias of drift regression: sample every k steps
x=sim(lambda x:-1.5*x,sig,2000,dt)
for k in (1,10,50,100):
    y=x[::k]; dy=np.diff(y); X=y[:-1]; print(' sampling interval %.2f: naive theta_hat %.3f  exact-discretisation estimate %.3f'%(k*dt,-(X@dy)/(X@X)/(k*dt),-np.log((X@y[1:])/(X@X))/(k*dt)))
