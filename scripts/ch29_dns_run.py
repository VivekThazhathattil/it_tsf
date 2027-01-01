"""Forced homogeneous isotropic turbulence, 64^3 pseudo-spectral DNS with passive scalar and tracers (data for ch29)."""
import numpy as np, scipy.fft as sf, time, sys, os
from scipy.ndimage import map_coordinates, spline_filter
N=64; nu=float(os.environ.get('NU',0.02)); P=float(os.environ.get('PIN',0.3)); dt=0.012; Sc=1.0; D=nu/Sc; G=1.0
T_spin, T_stat, T_dec = 8., 24., 6.
W=4
k1=np.fft.fftfreq(N,1./N); kz1=np.fft.rfftfreq(N,1./N)
KX,KY,KZ=np.meshgrid(k1,k1,kz1,indexing='ij'); K2=KX**2+KY**2+KZ**2; K2i=np.where(K2==0,1,K2); Kmag=np.sqrt(K2)
mask=(Kmag<N/3.)  # spherical 2/3 truncation
wgt=np.full(K2.shape,2.); wgt[:,:,0]=1.; wgt[:,:,-1]=1.
shell=np.rint(Kmag).astype(int); nsh=N//2
forced=(Kmag>0)&(Kmag<=2.5)
def ifft(a): return sf.irfftn(a,s=(N,N,N),workers=W)
def fft(a): return sf.rfftn(a,workers=W)
Kv=[KX,KY,KZ]
def proj(v):
    kd=(KX*v[0]+KY*v[1]+KZ*v[2])/K2i
    return [v[0]-KX*kd,v[1]-KY*kd,v[2]-KZ*kd]
def nonlin(uh,th):
    u=[ifft(c) for c in uh]
    om=[ifft(1j*(Kv[(i+1)%3]*uh[(i+2)%3]-Kv[(i+2)%3]*uh[(i+1)%3])) for i in range(3)]
    cr=[u[1]*om[2]-u[2]*om[1],u[2]*om[0]-u[0]*om[2],u[0]*om[1]-u[1]*om[0]]
    nl=proj([fft(c)*mask for c in cr])
    th_=ifft(th)
    nt=[-1j*Kv[i]*fft(u[i]*th_)*mask for i in range(3)]
    nth=nt[0]+nt[1]+nt[2]-G*uh[1]  # mean scalar gradient G along y: -u_y G
    return nl,nth
def shellsum(q): return np.bincount(shell.ravel(),weights=(wgt*q).ravel(),minlength=nsh+1)[:nsh+1]
rng=np.random.default_rng(1)
uh=[fft(rng.standard_normal((N,N,N))) for _ in range(3)]
uh=proj(uh); amp=np.where(Kmag>0,np.exp(-(Kmag/4.)**2)*Kmag**1,0)  # initial spectrum
uh=[c*amp*mask for c in uh]
e0=0.5*sum((wgt*abs(c)**2).sum() for c in uh)/N**6; uh=[c*np.sqrt(1.5/e0) for c in uh]
th=np.zeros(K2.shape,complex)
def energy(uh): return 0.5*sum((wgt*abs(c)**2).sum() for c in uh)/N**6
def diss(uh): return nu*sum((wgt*K2*abs(c)**2).sum() for c in uh)/N**6*1.0
Eexp=np.exp(-nu*K2*dt); Eexp_th=np.exp(-D*K2*dt)
def step(uh,th,forcing_on):
    def F(uh):
        if not forcing_on: return [0*c for c in uh]
        Ef=0.5*sum((wgt*abs(c)**2*forced).sum() for c in uh)/N**6
        return [P/(2*Ef)*c*forced/1. for c in uh]   # injects power P
    n1,nt1=nonlin(uh,th); f=F(uh)
    n1=[a+b for a,b in zip(n1,f)]
    u1=[Eexp*(c+dt*n) for c,n in zip(uh,n1)]; t1=Eexp_th*(th+dt*nt1)
    n2,nt2=nonlin(u1,t1); f2=F(u1); n2=[a+b for a,b in zip(n2,f2)]
    un=[Eexp*c+0.5*dt*(Eexp*a+b) for c,a,b in zip(uh,n1,n2)]
    tn=Eexp_th*th+0.5*dt*(Eexp_th*nt1+nt2)
    return un,tn
# ---- statistics
rec=dict(t=[],k=[],eps=[],forcing=[],thvar=[])
Ek=[];Tk=[];Dk=[];Eth=[]
SF=dict(); rs=np.arange(1,N//2+1)
Sp_ps=[1,2,3,4,5,6,8]
Sacc={('L',p):np.zeros(len(rs)) for p in Sp_ps}; Sabs={p:np.zeros(len(rs)) for p in Sp_ps}; S2T=np.zeros(len(rs)); nsnap=0
pdfm=[2,8,20]; pdf_samples={m:[] for m in pdfm}
Q_s=[];R_s=[];grad_s=[];acc_s=[];th_s=[];thgrad_s=[];misc=[]
trk=[]; npart=1500
x0=rng.uniform(0,N,(3,npart)); xp=x0.copy(); ptraj=[]; vtraj=[]; ttraj=[]
dx=2*np.pi/N
def snapshot(uh,th):
    global nsnap
    nsnap+=1
    u=[ifft(c) for c in uh]
    E=shellsum(sum(abs(c)**2 for c in uh))*0.5/N**6; Ek.append(E)
    Dk.append(2*nu*shellsum(K2*sum(abs(c)**2 for c in uh))*0.5/N**6)
    Eth.append(shellsum(abs(th)**2)*0.5/N**6)
    # transfer T(k)=Re sum conj(u) . NL (without forcing)
    nl,nth=nonlin(uh,th)
    Tk.append(shellsum(np.real(sum(np.conj(c)*n for c,n in zip(uh,nl)))) /N**6)
    # gradients
    A=np.empty((3,3,N,N,N))
    for i in range(3):
        for j in range(3): A[i,j]=ifft(1j*Kv[j]*uh[i])   # A_ij = du_i/dx_j
    S=0.5*(A+A.transpose(1,0,2,3,4)); Om=0.5*(A-A.transpose(1,0,2,3,4))
    s2=np.einsum('ij...,ij...->...',S,S); w2=2*np.einsum('ij...,ij...->...',Om,Om)
    trA2=np.einsum('ij...,ji...->...',A,A); trA3=np.einsum('ij...,jk...,ki...->...',A,A,A)
    Q=-0.5*trA2; R=-trA3/3.
    s3=np.einsum('ij...,jk...,ki...->...',S,S,S)
    om=np.array([A[2,1]-A[1,2],A[0,2]-A[2,0],A[1,0]-A[0,1]])
    wSw=np.einsum('i...,ij...,j...->...',om,S,om)
    eps_=2*nu*s2.mean()
    misc.append([eps_,s2.mean(),w2.mean(),s3.mean(),wSw.mean(),(A[0,0]**3).mean()/(A[0,0]**2).mean()**1.5,(A[0,0]**4).mean()/(A[0,0]**2).mean()**2,
                 (A[0,1]**4).mean()/(A[0,1]**2).mean()**2,(A[1,0]**2).mean()/(A[0,0]**2).mean(),(A[0,0]**2).mean(),(u[0]**2).mean(),(u[0]**4).mean()/(u[0]**2).mean()**2])
    sel=rng.integers(0,N**3,40000)
    Q_s.append(np.stack([Q.ravel()[sel],R.ravel()[sel]])); 
    grad_s.append(np.stack([A[0,0].ravel()[sel],A[0,1].ravel()[sel]]))
    # acceleration Du/Dt = d_t u + u.grad u
    ut=[ifft(n-nu*K2*c) for n,c in zip(nl,uh)]  # forcing omitted (low-k only)
    ug=[sum(u[j]*A[i,j] for j in range(3)) for i in range(3)]
    acc=np.array([ut[i]+ug[i] for i in range(3)])
    acc_s.append(acc.reshape(3,-1)[:,sel])
    # scalar
    thp=ifft(th); th_s.append(thp.ravel()[sel])
    gth=[ifft(1j*Kv[i]*th) for i in range(3)]
    thgrad_s.append(np.stack([g.ravel()[sel] for g in gth])); misc[-1]+= [D*sum((g**2).mean() for g in gth),(thp**2).mean(),(gth[1]**3).mean()/(gth[1]**2).mean()**1.5,(thp**4).mean()/(thp**2).mean()**2]
    # structure functions
    for m_i,m in enumerate(rs):
        for ax in range(3):
            d=np.roll(u[ax],-m,axis=ax)-u[ax]
            for p in Sp_ps: Sacc[('L',p)][m_i]+=(d**p).mean()/3; Sabs[p][m_i]+=(abs(d)**p).mean()/3
            d2=np.roll(u[(ax+1)%3],-m,axis=ax)-u[(ax+1)%3]; S2T[m_i]+=(d2**2).mean()/3
            if m in pdfm and ax==0: pdf_samples[m].append(np.roll(u[ax],-m,axis=ax).ravel()[sel]-u[ax].ravel()[sel])
# tracers
def advect(xp,u):
    uf=[spline_filter(c,order=3,mode='grid-wrap') for c in u]
    def vel(x): return np.array([map_coordinates(f,x,order=3,mode='grid-wrap',prefilter=False) for f in uf])
    v1=vel(xp); xm=xp+0.5*dt*v1/dx; v2=vel(xm)
    return xp+dt*v2/dx, v2
t=0.; it=0; tstart=time.time(); nsteps=int((T_spin+T_stat+T_dec)/dt)
snap_every=130; 
while t<T_spin+T_stat+T_dec-1e-9:
    forcing_on = t<T_spin+T_stat
    if it%25==0:
        rec['t'].append(t); rec['k'].append(energy(uh)); rec['eps'].append(diss(uh)); rec['forcing'].append(forcing_on)
        rec['thvar'].append(0.5*(wgt*abs(th)**2).sum()/N**6)
    if forcing_on and t>=T_spin and it%snap_every==0: snapshot(uh,th)
    if t>=T_spin and forcing_on:
        u_phys=[ifft(c) for c in uh]; xp,v=advect(xp,u_phys)
        ptraj.append(xp.copy()*dx); vtraj.append(v.copy()); ttraj.append(t)   # note: positions unwrapped below
    uh,th=step(uh,th,forcing_on); t+=dt; it+=1
    if it%200==0: print(f'it {it}/{nsteps} t={t:.2f} k={energy(uh):.3f} eps={diss(uh):.3f} wall={time.time()-tstart:.0f}s',flush=True)
# unwrap tracer positions (they were stored wrapped by map; we stored unwrapped since xp is never wrapped)
np.savez('C:/Users/tvivek/it_tsf/notes/ch29_dns.npz',N=N,nu=nu,P=P,D=D,G=G,rs=rs,
  t=np.array(rec['t']),k=np.array(rec['k']),eps=np.array(rec['eps']),forcing=np.array(rec['forcing']),thvar=np.array(rec['thvar']),
  Ek=np.array(Ek),Tk=np.array(Tk),Dk=np.array(Dk),Eth=np.array(Eth),misc=np.array(misc),
  Sp=np.array(Sp_ps),SL=np.array([Sacc[('L',p)]/nsnap for p in Sp_ps]),SA=np.array([Sabs[p]/nsnap for p in Sp_ps]),S2T=S2T/nsnap,
  pdfm=np.array(pdfm),pdf2=np.concatenate(pdf_samples[2]),pdf8=np.concatenate(pdf_samples[8]),pdf20=np.concatenate(pdf_samples[20]),
  QR=np.concatenate(Q_s,axis=1),grad=np.concatenate(grad_s,axis=1),acc=np.concatenate(acc_s,axis=1),th=np.concatenate(th_s),thgrad=np.concatenate(thgrad_s,axis=1),
  ptraj=np.array(ptraj),vtraj=np.array(vtraj),ttraj=np.array(ttraj))
print('saved',nsnap)
