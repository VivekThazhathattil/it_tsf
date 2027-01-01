import numpy as np
# periodic Burgers u_t+u u_x=nu u_xx, centred FD, N=64; reference = RK4 small dt; compare CN variants at T=1
N=64;h=2*np.pi/N;x=np.arange(N)*h;nu=0.1
I=np.eye(N);Dx=(np.roll(I,-1,1)-np.roll(I,1,1))/(2*h);Dxx=(np.roll(I,-1,1)-2*I+np.roll(I,1,1))/h**2
F=lambda u:-u*(Dx@u)+nu*(Dxx@u);u0=np.sin(x)+0.5
def rk4(u,dt,n):
    for _ in range(n):
        k1=F(u);k2=F(u+dt/2*k1);k3=F(u+dt/2*k2);k4=F(u+dt*k3);u=u+dt/6*(k1+2*k2+2*k3+k4)
    return u
ref=rk4(u0,1e-3,1000)
def cn(dt,mode):
    n=int(round(1/dt));u=u0.copy();up=None
    for s in range(n):
        if mode=='newton':
            v=u.copy()
            for _ in range(20):
                G=v-u-dt/2*(F(v)+F(u));J=I-dt/2*(-np.diag(Dx@v)-np.diag(v)@Dx+nu*Dxx)
                dv=np.linalg.solve(J,-G);v=v+dv
                if abs(dv).max()<1e-13:break
        else:
            a=u if (mode=='lag' or up is None) else 1.5*u-0.5*up   # coefficient frozen
            M=I-dt/2*(-np.diag(a)@Dx+nu*Dxx);R=u+dt/2*(F(u)+(-np.diag(a)@Dx@u*0)+nu*(Dxx@u))
            # CN with frozen advecting velocity a: (u^{n+1}-u^n)/dt=-a u_x^{avg}+nu u_xx^{avg}
            M=I-dt/2*(-np.diag(a)@Dx+nu*Dxx);R=(I+dt/2*(-np.diag(a)@Dx+nu*Dxx))@u
            v=np.linalg.solve(M,R)
        up=u;u=v
    return abs(u-ref).max()
for mode in ('newton','lag','extrap'):
    e=[cn(dt,mode) for dt in (0.1,0.05,0.025)];print(mode,e,[e[0]/e[1],e[1]/e[2]])
