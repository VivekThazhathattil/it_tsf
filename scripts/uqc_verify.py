import numpy as np, sympy as sp
rng=np.random.default_rng(1)
# Q2: synthetic isotropic solenoidal Gaussian field
N=64; k1=np.fft.fftfreq(N,1/N); kx,ky,kz=np.meshgrid(k1,k1,k1,indexing='ij'); k=np.sqrt(kx**2+ky**2+kz**2); k[0,0,0]=1
E=k**4*np.exp(-(k/6)**2)  # model spectrum shape
amp=np.sqrt(E/(4*np.pi*k**2)); amp[0,0,0]=0
uh=[]
for _ in range(3): uh.append(amp*(rng.normal(size=(N,N,N))+1j*rng.normal(size=(N,N,N))))
kv=[kx,ky,kz]; kd=sum(kv[i]*uh[i] for i in range(3))/k**2
uh=[uh[i]-kv[i]*kd for i in range(3)]
u=[np.fft.ifftn(c).real for c in uh]
print('rms',[x.std() for x in u],'corr uv',np.corrcoef(u[0].ravel(),u[1].ravel())[0,1])
dux=np.fft.ifftn(1j*kx*uh[0]).real; duy=np.fft.ifftn(1j*ky*uh[0]).real
print('<(du/dx)^2>',(dux**2).mean(),'<(du/dy)^2>',(duy**2).mean(),'ratio',(duy**2).mean()/(dux**2).mean())
# Q4 Stuart-Landau
s,l=0.1,1.0; A=1e-3; dt=0.01
for i in range(int(200/dt)): A+=dt*(s*A-l*A**3)
print('SL sat',A,np.sqrt(s/l))
# Q5 time-scale ratios
S=20;nu=1.5e-5;eps=1.0;L=0.1
teta=(nu/eps)**.5; tL=eps**(-1/3)*L**(2/3); print('tau_eta',teta,'S tau_eta',S*teta,'tau_L',tL,'S tau_L',S*tL)
# Q7 Galilean
x,y,z,t=sp.symbols('x y z t'); V=sp.symbols('V1 V2 V3')
u0=[sp.sin(x+t)*sp.cos(y), sp.cos(x*z)+y*t, sp.exp(-x*y)*sp.sin(z)]
X=[x,y,z]
sub={x:x+V[0]*t,y:y+V[1]*t,z:z+V[2]*t}
up=[u0[i].subs(sub,simultaneous=True)-V[i] for i in range(3)]
Ap=sp.Matrix(3,3,lambda i,j:sp.diff(up[i],X[j]))
A0=sp.Matrix(3,3,lambda i,j:sp.diff(u0[i],X[j])).subs(sub,simultaneous=True)
print('Galilean diff',sp.simplify(Ap-A0))
# Q9 identity
f=[sp.Function('u%d'%i)(x,y,z) for i in range(3)]
Af=sp.Matrix(3,3,lambda i,j:sp.diff(f[i],X[j]))
ok=all(sp.simplify(sp.diff(sum(f[k]*sp.diff(f[i],X[k]) for k in range(3)),X[j])-sum(f[k]*sp.diff(Af[i,j],X[k]) for k in range(3))-(Af*Af)[i,j])==0 for i in range(3) for j in range(3))
print('identity',ok)
# Q11 antisym part -> vortex stretching
B=rng.normal(size=(3,3)); B-=np.trace(B)/3*np.eye(3)
S_=(B+B.T)/2; O=(B-B.T)/2
om=np.array([O[2,1]-O[1,2],O[0,2]-O[2,0],O[1,0]-O[0,1]])  # omega_i=eps_ijk A_kj -> check below
om=np.array([B[2,1]-B[1,2],B[0,2]-B[2,0],B[1,0]-B[0,1]])
dO=-(S_@O+O@S_)
dom=np.array([dO[2,1]-dO[1,2],dO[0,2]-dO[2,0],dO[1,0]-dO[0,1]])
print('domega',dom,'S omega',S_@om)
# restricted Euler Q,R
def QR(A):
    A2=A@A; return -0.5*np.trace(A2), -np.trace(A2@A)/3
A=np.diag([1.,1,-2]); print('QR(1,1,-2)',QR(A))
M=rng.normal(size=(200000,3,3)); M-=np.trace(M,axis1=1,axis2=2)[:,None,None]/3*np.eye(3)
def stepRE(M,dt):
    t2=np.trace(M@M,axis1=1,axis2=2)
    return M+dt*(-(M@M)+t2[:,None,None]/3*np.eye(3))
def stats(M):
    A2=M@M; Q=-0.5*np.trace(A2,axis1=1,axis2=2); R=-np.trace(A2@M,axis1=1,axis2=2)/3
    n=np.sqrt(np.mean(np.trace(M@M.transpose(0,2,1),axis1=1,axis2=2)))
    Qn=Q/n**2;Rn=R/n**3;D=Qn**3+27/4*Rn**2
    return Rn.mean(),(Rn>0).mean(),((Qn<0)&(Rn>0)).mean(),(D>0).mean()
print('gauss <R>,P(R>0),P(Q<0,R>0),P(D>0)',stats(M))
T=0
for i in range(300):
    M=stepRE(M,0.002); 
    if i in (99,199,299): print('t',(i+1)*0.002*np.sqrt(np.mean(np.trace(M@M.transpose(0,2,1),axis1=1,axis2=2)))/1, stats(M))
# Q3 force
dl=0.05; print('force',0.01*16*4/(3*np.sqrt(3))/dl)
