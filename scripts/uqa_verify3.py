import numpy as np
rng=np.random.default_rng(3)
# mesh: channel with bump, 41x21
ni,nj=41,21
xi=np.linspace(0,1,ni);eta=np.linspace(0,1,nj)
xb=np.linspace(0,4,ni);yb=0.35*np.exp(-((xb-2)/0.5)**2)
X=np.zeros((ni,nj));Y=np.zeros((ni,nj))
for i in range(ni):
    for j in range(nj):
        X[i,j]=xb[i];Y[i,j]=yb[i]+(1-yb[i]/1.0)*eta[j]*1.0 if False else yb[i]+(1.0-yb[i])*eta[j]
X0,Y0=X.copy(),Y.copy()
def quality(X,Y):
    # signed area of cells and min corner jacobian
    a=[];
    for (di,dj) in [(0,0)]:pass
    x00=X[:-1,:-1];x10=X[1:,:-1];x11=X[1:,1:];x01=X[:-1,1:]
    y00=Y[:-1,:-1];y10=Y[1:,:-1];y11=Y[1:,1:];y01=Y[:-1,1:]
    area=0.5*((x00*y10-x10*y00)+(x10*y11-x11*y10)+(x11*y01-x01*y11)+(x01*y00-x00*y01))
    # corner jacobians
    def J(ax,ay,bx,by,cx,cy):return (bx-ax)*(cy-ay)-(by-ay)*(cx-ax)
    js=[J(x00,y00,x10,y10,x01,y01),J(x10,y10,x11,y11,x00,y00),J(x11,y11,x01,y01,x10,y10),J(x01,y01,x00,y00,x11,y11)]
    jm=np.min(js,axis=0)
    return area,jm
# perturb interior
Xp=X.copy();Yp=Y.copy()
dx=0.1;dy=0.04
Xp[1:-1,1:-1]+=rng.uniform(-1,1,(ni-2,nj-2))*0.6*(xb[1]-xb[0]);Yp[1:-1,1:-1]+=rng.uniform(-1,1,(ni-2,nj-2))*0.6*0.05
def rep(tag,X,Y):
    a,jm=quality(X,Y);print(tag,'cells',a.size,'min area %.2e'%a.min(),'inverted',int((jm<=0).sum()),'min corner J %.2e'%jm.min(),'area ratio max/min %.1f'%(a.max()/a.min()))
rep('algebraic',X0,Y0);rep('perturbed',Xp,Yp)
def winslow(X,Y,it):
    X=X.copy();Y=Y.copy()
    for k in range(it):
        for (i0) in (0,1):
            pass
        xe=(X[2:,1:-1]-X[:-2,1:-1])/2;ye=(Y[2:,1:-1]-Y[:-2,1:-1])/2
        xn=(X[1:-1,2:]-X[1:-1,:-2])/2;yn=(Y[1:-1,2:]-Y[1:-1,:-2])/2
        a=xn**2+yn**2;b=xe*xn+ye*yn;c=xe**2+ye**2
        def upd(F):
            Fe=(F[2:,1:-1]+F[:-2,1:-1]);Fn=(F[1:-1,2:]+F[1:-1,:-2])
            Fx=(F[2:,2:]-F[2:,:-2]-F[:-2,2:]+F[:-2,:-2])/4
            return (a*Fe+c*Fn-2*b*Fx)/(2*(a+c))
        Xn=upd(X);Yn=upd(Y)
        X[1:-1,1:-1]=Xn;Y[1:-1,1:-1]=Yn
    return X,Y
def lap(X,Y,it):
    X=X.copy();Y=Y.copy()
    for k in range(it):
        for F in (X,Y):
            F[1:-1,1:-1]=0.25*(F[2:,1:-1]+F[:-2,1:-1]+F[1:-1,2:]+F[1:-1,:-2])
    return X,Y
for it in [10,100,1000]:
    Xs,Ys=winslow(Xp,Yp,it);rep('winslow %d'%it,Xs,Ys)
Xl,Yl=lap(Xp,Yp,200);rep('laplacian smoothing 200',Xl,Yl)
# boundary fixed so check boundary spacing preserved
# Q14 multigrid 1D and 2D Poisson
def jac1d(u,f,h,w,n):
    for _ in range(n):
        u[1:-1]=(1-w)*u[1:-1]+w*0.5*(u[2:]+u[:-2]+h*h*f[1:-1])
    return u
N=64;h=1/N;x=np.linspace(0,1,N+1)
print('1D weighted Jacobi w=2/3 damping per sweep of mode k (N=64):')
for k in [1,2,4,8,16,32,48,60]:
    th=k*np.pi*h;print(k,round(1-4/3*np.sin(th/2)**2,3),end='; ')
print()
# 2D Poisson V-cycle
def smooth_rb(u,f,h,n):
    for _ in range(n):
        for p in (0,1):
            for i in range(1,u.shape[0]-1):
                j0=1+((i+p)%2)
                u[i,j0:-1:2]=0.25*(u[i-1,j0:-1:2]+u[i+1,j0:-1:2]+u[i,j0-1:-2:2]+u[i,j0+1::2]+h*h*f[i,j0:-1:2])
    return u
def resid(u,f,h):
    r=np.zeros_like(u);r[1:-1,1:-1]=f[1:-1,1:-1]-(4*u[1:-1,1:-1]-u[2:,1:-1]-u[:-2,1:-1]-u[1:-1,2:]-u[1:-1,:-2])/h/h;return r
def restrict(r):
    c=np.zeros(((r.shape[0]-1)//2+1,)*2);c[1:-1,1:-1]=(4*r[2:-1:2,2:-1:2]+2*(r[1:-2:2,2:-1:2]+r[3::2,2:-1:2]+r[2:-1:2,1:-2:2]+r[2:-1:2,3::2])+r[1:-2:2,1:-2:2]+r[3::2,1:-2:2]+r[1:-2:2,3::2]+r[3::2,3::2])/16;return c
def prolong(c):
    n=(c.shape[0]-1)*2+1;f=np.zeros((n,n));f[::2,::2]=c
    f[1::2,::2]=0.5*(c[:-1,:]+c[1:,:]);f[::2,1::2]=0.5*(c[:,:-1]+c[:,1:]);f[1::2,1::2]=0.25*(c[:-1,:-1]+c[1:,:-1]+c[:-1,1:]+c[1:,1:]);return f
def vcycle(u,f,h):
    if u.shape[0]<=3:
        u[1,1]=h*h*f[1,1]/4;return u
    u=smooth_rb(u,f,h,2);r=resid(u,f,h);e=vcycle(np.zeros((r.shape[0]-1)//2+1 and (((r.shape[0]-1)//2+1),)*2),restrict(r),2*h);u+=prolong(e);u=smooth_rb(u,f,h,2);return u
for N in [32,64,128]:
    h=1/N;xx=np.linspace(0,1,N+1);Xg,Yg=np.meshgrid(xx,xx,indexing='ij');f=2*np.pi**2*np.sin(np.pi*Xg)*np.sin(np.pi*Yg)
    u=np.zeros_like(f);r0=np.linalg.norm(resid(u,f,h));rs=[r0]
    for c in range(8):
        u=vcycle(u,f,h);rs.append(np.linalg.norm(resid(u,f,h)))
    rs=np.array(rs);print('N',N,'residual factors',np.round(rs[1:]/rs[:-1],3)[:5],'cycles to 1e-6',np.argmax(rs/r0<1e-6),'err vs exact',np.abs(u-np.sin(np.pi*Xg)*np.sin(np.pi*Yg)).max())
# Q16
d=0.01;U=50;Qj=np.pi/4*d*d*U;print('Qj',Qj)
xf=0.1/0.094;print('x where half-width=R=0.1',xf,'x/d',xf/d,'entrained Q',0.32*xf/d*Qj,'coflow speed',0.32*xf/d*Qj/(np.pi*0.1**2))
