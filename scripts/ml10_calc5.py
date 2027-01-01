import numpy as np
rng=np.random.default_rng(3); d,m=2,8
th=dict(W1=rng.normal(size=(m,d))*0.8,b1=rng.normal(size=m)*0.3,W2=rng.normal(size=(d,m))*0.8)
def f(h,th,lam): return -lam*h+th['W2']@np.tanh(th['W1']@h+th['b1'])
def Jt(h,th,lam): t=np.tanh(th['W1']@h+th['b1']); return -lam*np.eye(d)+th['W2']@np.diag(1-t**2)@th['W1']
def vjp(h,a,th,lam):  # returns a^T df/dh (as vector) and param grads of a^T f
    t=np.tanh(th['W1']@h+th['b1']); s=(1-t**2); w=th['W2'].T@a
    gh=-lam*a+th['W1'].T@(s*w); g=dict(W1=np.outer(s*w,h),b1=s*w,W2=np.outer(a,t)); return gh,g
def zero(): return {k:np.zeros_like(v) for k,v in th.items()}
def add(g,g2,c=1.): 
    for k in g: g[k]+=c*g2[k]
def fwd(h0,T,N,th,lam,store=False):
    dt=T/N; h=h0.copy(); H=[h.copy()]
    for n in range(N):
        k1=f(h,th,lam);k2=f(h+dt/2*k1,th,lam);k3=f(h+dt/2*k2,th,lam);k4=f(h+dt*k3,th,lam); h=h+dt/6*(k1+2*k2+2*k3+k4); H.append(h.copy())
    return H
tgt=np.array([0.5,-0.3]); loss=lambda H:0.5*np.sum((H[-1]-tgt)**2)
def discrete_adj(H,T,N,th,lam):
    dt=T/N; a=H[-1]-tgt; g=zero()
    for n in range(N-1,-1,-1):
        h=H[n]; y1=h; k1=f(y1,th,lam); y2=h+dt/2*k1; k2=f(y2,th,lam); y3=h+dt/2*k2; k3=f(y3,th,lam); y4=h+dt*k3
        kb4=dt/6*a; kb3=dt/3*a; kb2=dt/3*a; kb1=dt/6*a; ab=a.copy()
        y4b,g4=vjp(y4,kb4,th,lam); add(g,g4); ab+=y4b; kb3=kb3+dt*y4b
        y3b,g3=vjp(y3,kb3,th,lam); add(g,g3); ab+=y3b; kb2=kb2+dt/2*y3b
        y2b,g2=vjp(y2,kb2,th,lam); add(g,g2); ab+=y2b; kb1=kb1+dt/2*y2b
        y1b,g1=vjp(y1,kb1,th,lam); add(g,g1); ab+=y1b; a=ab
    return g,a
def cont_adj(hT,T,N,th,lam):
    # integrate [h, a, g] backward in time from T to 0 with RK4 (state reconstructed backward, no stored trajectory)
    dt=-T/N; h=hT.copy(); a=hT-tgt; g=zero(); gf=lambda g:np.concatenate([g[k].ravel() for k in ('W1','b1','W2')])
    def aug(h,a):  # dh/dt=f, da/dt=-a^T df/dh, dg/dt=-a^T df/dth
        gh,gg=vjp(h,a,th,lam); return f(h,th,lam),-gh,{k:-v for k,v in gg.items()}
    for n in range(N):
        K=[];
        k1=aug(h,a); k2=aug(h+dt/2*k1[0],a+dt/2*k1[1]); k3=aug(h+dt/2*k2[0],a+dt/2*k2[1]); k4=aug(h+dt*k3[0],a+dt*k3[1])
        h=h+dt/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]); a=a+dt/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1])
        for k in g: g[k]+=dt/6*(k1[2][k]+2*k2[2][k]+2*k3[2][k]+k4[2][k])
    # g integrated from T to 0 has sign: dL/dth = int_T^0 (-a^T df/dth) dt  -> as accumulated
    return g,a,h
h0=np.array([1.0,0.5]); T=3.0
def relerr(g,gref): return np.linalg.norm(np.concatenate([(g[k]-gref[k]).ravel() for k in g]))/np.linalg.norm(np.concatenate([gref[k].ravel() for k in g]))
def fdgrad(N,lam,e=1e-6):
    g=zero()
    for k in th:
        for idx in np.ndindex(*th[k].shape):
            p=dict((kk,v.copy()) for kk,v in th.items()); p[k][idx]+=e; m_=dict((kk,v.copy()) for kk,v in th.items()); m_[k][idx]-=e
            g[k][idx]=(loss(fwd(h0,T,N,p,lam))-loss(fwd(h0,T,N,m_,lam)))/(2*e)
    return g
for lam in (0.,10.):
    print('--- linear damping lam =',lam,' T =',T)
    for N in (20,40,80,160):
        H=fwd(h0,T,N,th,lam); ga,aa=discrete_adj(H,T,N,th,lam); gd=fdgrad(N,lam)
        gc,ac,hrec=cont_adj(H[-1],T,N,th,lam)
        print('N=%3d  discrete adjoint vs FD of same code: %.1e   continuous adjoint vs discrete: %.1e   state reconstruction error |h0rec-h0|=%.1e   dL/dh0 disc %s cont %s'%(N,relerr(ga,gd),relerr(gc,ga),np.linalg.norm(hrec-h0),np.round(aa,4),np.round(ac,4)))
print('memory: discrete adjoint stores N=160 states of dim',d,'; continuous adjoint stores 1 state. For a CFD field with 1e6 unknowns and 1e4 steps: 8e10 bytes in double =',8*1e6*1e4/1e9,'GB')
