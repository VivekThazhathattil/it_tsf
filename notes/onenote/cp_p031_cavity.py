import numpy as np, sys, time
def ddx(a,dx,m,ax):
    a=np.moveaxis(a,ax,0);d=np.empty_like(a)
    if m=='c':
        d[1:-1]=(a[2:]-a[:-2])/(2*dx);d[0]=(a[1]-a[0])/dx;d[-1]=(a[-1]-a[-2])/dx
    elif m=='f':
        d[:-1]=(a[1:]-a[:-1])/dx;d[-1]=(a[-1]-a[-2])/dx
    else:
        d[1:]=(a[1:]-a[:-1])/dx;d[0]=(a[1]-a[0])/dx
    return np.moveaxis(d,0,ax)
def run(Re=100,M=0.2,N=41,tend=60,sigma=0.8,verbose=True):
    h=1.0/(N-1);c=1/M;mu=1/Re
    x=np.linspace(0,1,N)
    rho=np.ones((N,N));u=np.zeros((N,N));v=np.zeros((N,N))   # arrays indexed [i(x), j(y)]
    def bc(rho,u,v):
        u[:]=u;u[0,:]=0;u[-1,:]=0;u[:,0]=0;u[:,-1]=1.0;v[0,:]=0;v[-1,:]=0;v[:,0]=0;v[:,-1]=0
        rho[0,:]=rho[1,:];rho[-1,:]=rho[-2,:];rho[:,0]=rho[:,1];rho[:,-1]=rho[:,-2]
    def rhs(rho,u,v,mx,my):
        # mx: differencing of F in x ; my of G in y ; viscous normal derivatives use the opposite one-sided direction
        opp={'f':'b','b':'f'}
        p=rho*c*c
        def stresses(dirx,diry):
            ux=ddx(u,h,opp[dirx],0);vy=ddx(v,h,opp[diry],1)
            # F flux: txx uses ux(opposite x), vy(central); txy uses uy(central), vx(opposite x)
            txx=mu*(4/3*ddx(u,h,opp[dirx],0)-2/3*ddx(v,h,'c',1))
            txyF=mu*(ddx(u,h,'c',1)+ddx(v,h,opp[dirx],0))
            tyy=mu*(4/3*ddx(v,h,opp[diry],1)-2/3*ddx(u,h,'c',0))
            txyG=mu*(ddx(u,h,opp[diry],1)+ddx(v,h,'c',0))
            return txx,txyF,tyy,txyG
        txx,txyF,tyy,txyG=stresses(mx,my)
        m1=rho*u;m2=rho*v
        F=[m1,m1*u+p-txx,m1*v-txyF]
        G=[m2,m2*u-txyG,m2*v+p-tyy]
        return [-(ddx(F[k],h,mx,0)+ddx(G[k],h,my,1)) for k in range(3)]
    t=0;n=0;t0=time.time()
    while t<tend:
        nu=4/3*mu/rho.min()
        dt=sigma/np.max((np.abs(u)+c)/h+(np.abs(v)+c)/h+2*nu*2/h**2)
        Q=[rho,rho*u,rho*v]
        R=rhs(rho,u,v,'f','f')
        Qs=[Q[k]+dt*R[k] for k in range(3)]
        rs=Qs[0].copy();us=Qs[1]/rs;vs=Qs[2]/rs;bc(rs,us,vs)
        R2=rhs(rs,us,vs,'b','b')
        Qn=[0.5*(Q[k]+rs*[1,us,vs][k]+dt*R2[k]) for k in range(3)]
        rho=Qn[0].copy();u=Qn[1]/rho;v=Qn[2]/rho;bc(rho,u,v)
        t+=dt;n+=1
        if not np.isfinite(rho).all() or rho.max()>50 or rho.min()<0.0: return None,n,t
    ymid=np.linspace(0,1,N);um=u[N//2,:]
    return dict(x=x,u=u,v=v,rho=rho,t=t,n=n),n,time.time()-t0
if __name__=='__main__':
    Re=float(sys.argv[1]);M=float(sys.argv[2]);N=int(sys.argv[3]);tend=float(sys.argv[4]);sg=float(sys.argv[5])
    r,n,tm=run(Re,M,N,tend,sg)
    if r is None: print('UNSTABLE after',n,'steps t=',tm);sys.exit()
    u=r['u'];y=r['x'];um=u[N//2,:] if N%2 else 0.5*(u[N//2-1]+u[N//2])
    k=np.argmin(um);print('Re',Re,'M',M,'N',N,'steps',n,'cpu',round(tm),'u_min centreline',um[k],'at y',y[k],'rho range',r['rho'].min(),r['rho'].max(),'max|v| centre horiz',np.abs(r['v'][:,N//2]).max())
    vh=r['v'][:,N//2];print('v max',vh.max(),'at x',y[np.argmax(vh)],'v min',vh.min(),'at x',y[np.argmin(vh)])
