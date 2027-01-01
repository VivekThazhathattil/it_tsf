import numpy as np
for h in (0.1,0.05,0.025,0.0125):
    yv=np.arange(0,1+h/2,h); psi=yv**2/2-yv**3/3
    o1=-2*(psi[1]-psi[0])/h**2; o2=-(8*psi[1]-psi[2]-7*psi[0])/(2*h**2)
    print('h',h,'Thom err',abs(o1+1),'2nd err',abs(o2+1))
def cgl(mu0,mu2,U=2.0,N=600,L=60):
    x=np.linspace(-L,L,N);h=x[1]-x[0];mu=mu0-mu2*x**2
    D1=(np.diag(np.ones(N-1),1)-np.diag(np.ones(N-1),-1))/(2*h);D2=(np.diag(np.ones(N-1),1)-2*np.eye(N)+np.diag(np.ones(N-1),-1))/h**2
    ev=np.linalg.eigvals(-U*D1+np.diag(mu)+D2);i=np.argmax(ev.real);return ev[i],mu0-U**2/4
for mu0 in (0.8,1.5,3.0):
    print('mu0',mu0,'lead eig',cgl(mu0,0.02),'local absolute rate at centre',mu0-1.0)
