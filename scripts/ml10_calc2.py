import numpy as np
# PINN for -u''=f on (0,1), u(0)=u(1)=0, u*=sin(pi x)+0.5 sin(8 pi x); 1-hidden-layer tanh, hand-derived gradients, Adam
xs=np.linspace(0,1,201); xb=np.array([0.,1.])
f=lambda x: np.pi**2*np.sin(np.pi*x)+0.5*64*np.pi**2*np.sin(8*np.pi*x)
ustar=lambda x: np.sin(np.pi*x)+0.5*np.sin(8*np.pi*x)
def net(p,x,m):
    c,w,b,d=p[:m],p[m:2*m],p[2*m:3*m],p[3*m]; z=np.outer(x,w)+b; t=np.tanh(z); return t,z,c,w,b,d
def loss_grad(p,m,lam):
    t,z,c,w,b,d=net(p,xs,m); g=-2*t+2*t**3; gp=(-2+6*t**2)*(1-t**2)
    upp=(w**2*g)@c; r=-upp-f(xs)   # residual of -u''=f
    L=np.mean(r**2)
    # d r/d theta = -d upp/d theta
    dc=-(w**2*g); dw=-(c*(2*w*g+w**2*xs[:,None]*gp)); db=-(c*w**2*gp)
    gr=np.concatenate([2*(r[:,None]*dc).mean(0),2*(r[:,None]*dw).mean(0),2*(r[:,None]*db).mean(0),[0.]])
    tb,zb,_,_,_,_=net(p,xb,m); ub=tb@c+d; Lb=np.sum(ub**2)
    dub_c=tb; dub_w=c*(1-tb**2)*xb[:,None]; dub_b=c*(1-tb**2)
    gb=np.concatenate([2*(ub[:,None]*dub_c).sum(0),2*(ub[:,None]*dub_w).sum(0),2*(ub[:,None]*dub_b).sum(0),[2*ub.sum()]])
    return L+lam*Lb,gr+lam*gb
def uval(p,m,x): t=net(p,x,m)[0]; return t@p[:m]+p[3*m]
def modes(p,m):
    u=uval(p,m,xs); e=u-ustar(xs); 
    return [2*np.trapezoid(e*np.sin(k*np.pi*xs),xs)/(1 if k==1 else 0.5) for k in (1,8)]
def fd_check():
    m=5; rng=np.random.default_rng(1); p=rng.normal(size=3*m+1); L,g=loss_grad(p,m,10.); e=1e-6; gn=np.zeros_like(p)
    for i in range(len(p)): q=p.copy(); q[i]+=e; q2=p.copy(); q2[i]-=e; gn[i]=(loss_grad(q,m,10.)[0]-loss_grad(q2,m,10.)[0])/(2*e)
    print('grad check rel err',np.linalg.norm(g-gn)/np.linalg.norm(g))
def run(sw,m=100,its=20000,lr=3e-3,seed=0,lam=10.):
    rng=np.random.default_rng(seed); p=np.concatenate([rng.normal(size=m)/np.sqrt(m),rng.normal(size=m)*sw,rng.uniform(-1,1,m)*sw,[0.]])
    mom=np.zeros_like(p); v=np.zeros_like(p); out=[]
    for i in range(1,its+1):
        L,g=loss_grad(p,m,lam); mom=0.9*mom+0.1*g; v=0.999*v+0.001*g*g
        p-=lr*(mom/(1-0.9**i))/(np.sqrt(v/(1-0.999**i))+1e-8)
        if i in (200,1000,5000,20000): out.append((i,L,*modes(p,m)))
    return out

def run2(sw,m=100,its=8000,lr=3e-3,seed=0,lam=10.):
    rng=np.random.default_rng(seed); p=np.concatenate([rng.normal(size=m)/np.sqrt(m),rng.normal(size=m)*sw,rng.uniform(-1,1,m)*sw,[0.]])
    mom=np.zeros_like(p); v=np.zeros_like(p); hist=[]
    for i in range(1,its+1):
        L,g=loss_grad(p,m,lam); mom=0.9*mom+0.1*g; v=0.999*v+0.001*g*g
        p-=lr*(mom/(1-0.9**i))/(np.sqrt(v/(1-0.999**i))+1e-8)
        if i%100==0: e1,e8=modes(p,m); u=uval(p,m,xs); hist.append((i,L,abs(e1)/1,abs(e8)/0.5,np.linalg.norm(u-ustar(xs))/np.linalg.norm(ustar(xs))))
    return np.array(hist)
if __name__=="__main__":
    import pickle; R={}
    for sw in (1.,8.,20.):
        for seed in (0,1,2):
            h=run2(sw,seed=seed); R[(sw,seed)]=h
            ok=np.where(h[:,4]<0.1)[0]; print('scale',sw,'seed',seed,'first it with rel L2 err<0.1:',h[ok[0],0] if len(ok) else None,'final rel err %.3f'%h[-1,4])
    pickle.dump(R,open('../notes/onenote/ml10_pinn.pkl','wb'))
