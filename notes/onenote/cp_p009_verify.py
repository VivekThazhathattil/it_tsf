import numpy as np, itertools
# P221
C=1.5; a=(1.5*C)**-1.5; print("CE",np.pi*a,"Cnu",a/np.pi)
# P220 sphere average of (r.grad U)^2 : <r_j r_k>=D^2/3 delta
rng=np.random.default_rng(1); G=rng.normal(size=(3,3)); r=rng.normal(size=(200000,3)); r/=np.linalg.norm(r,axis=1)[:,None]
F2=np.mean(np.sum((r@G.T)**2,axis=1)); print("F2",F2,np.sum(G*G)/3)
S=(G+G.T)/2; Om=(G-G.T)/2; print("S2+Om2",np.sum(S*S)+np.sum(Om*Om),np.sum(G*G)); print("cq",0.19**2*3**.5, 3**-.25*0.0626**.5)
# P215/P214 1D: L = hat(ubar ubar) - hat(ubar)hat(ubar), test sharp filter kc, field with modes up to kg
N=256; u=rng.normal(size=N); k=np.fft.fftfreq(N,1/N); kg=20; kc=8
uh=np.fft.fft(u); uh[abs(k)>kg]=0; ub=np.fft.ifft(uh).real
def sharp(f,kcut): F=np.fft.fft(f); F[abs(k)>kcut]=0; return np.fft.ifft(F).real
v=rng.normal(size=N); vh=np.fft.fft(v); vh[abs(k)>kg]=0; vb=np.fft.ifft(vh).real
L=sharp(ub*vb,kc)-sharp(ub,kc)*sharp(vb,kc)
Lh=np.fft.fft(L)/N; U=np.fft.fft(ub)/N; V=np.fft.fft(vb)/N
ki=np.round(k).astype(int); pred=np.zeros(N,complex)
for i in range(N):
  for j in range(N):
    kk=(ki[i]+ki[j]+N//2)%N-N//2
    if abs(kk)<=kc and not (abs(ki[i])<=kc and abs(ki[j])<=kc): pred[(kk)%N]+=U[i]*V[j]
m=abs(ki)<=kc;print("L formula err",abs((Lh-pred)[m]).max(), abs(Lh[m]).max())
# only both-outside terms?
pred2=np.zeros(N,complex)
for i in range(N):
  for j in range(N):
    kk=(ki[i]+ki[j]+N//2)%N-N//2
    if abs(kk)<=kc and abs(ki[i])>kc and abs(ki[j])>kc: pred2[kk%N]+=U[i]*V[j]
print("both-outside only err",abs(Lh-pred2).max())
# P219 Galilean: gaussian filter vs sharp
x=np.linspace(0,2*np.pi,N,endpoint=False)
def gauss(f,s=0.3): F=np.fft.fft(f); return np.fft.ifft(F*np.exp(-0.5*(s*k)**2)).real
w=np.sin(x)+0.5*np.sin(5*x)+0.3*np.cos(9*x)
for name,fl in (("gauss",gauss),("sharp",lambda f:sharp(f,6))):
  m=lambda w:fl(fl(w)*fl(w))-fl(w)*fl(w); print(name,abs(m(w+3.0)-m(w)).max())
# P222 truncation
f=np.sin; x0=0.7
for h in (0.1,0.05):
  print(h,(f(x0)-f(x0-h))/h-np.cos(x0), -h/2*(-np.sin(x0)), (f(x0+h)-2*f(x0)+f(x0-h))/h**2-(-np.sin(x0)),h**2/12*np.sin(x0))
# P229: verify strategy 12 coins, possibly none/heavy/light, 3 weighings
def w(c,L,R):
    l=sum(c[i] for i in L); r=sum(c[i] for i in R); return (l>r)-(l<r)
def run(c):
    # coins 1..12 index 0..11
    o=w(c,[0,1,2,3],[4,5,6,7])
    if o==0:
        o2=w(c,[8,9,10],[0,1,2])
        if o2==0:
            o3=w(c,[11],[0]); return ('12',o3) if o3 else ('none',0)
        if o2>0: # 9,10,11 heavy among
            o3=w(c,[8],[9]); return ('heavy',[8,9,10][0 if o3>0 else 1 if o3<0 else 2]+1)
        o3=w(c,[8],[9]); return ('light',[8,9,10][0 if o3<0 else 1 if o3>0 else 2]+1)
    s=o # left heavy if 1 else mirror: swap pans roles
    A=[0,1,2,3] if s>0 else [4,5,6,7]; B=[4,5,6,7] if s>0 else [0,1,2,3]
    # A suspected heavy, B suspected light
    o2=w(c,[A[0],A[1],B[0]],[A[2],B[1],8])
    if o2==0:
        o3=w(c,[B[2]],[B[3]]); 
        return ('light',(B[2] if o3<0 else B[3])+1) if o3 else ('heavy',A[3]+1)
    if o2>0: # A0,A1 heavy or B1 light
        o3=w(c,[A[0]],[A[1]]); return ('heavy',(A[0] if o3>0 else A[1])+1) if o3 else ('light',B[1]+1)
    o3=w(c,[A[2]],[8]); return ('heavy',A[2]+1) if o3>0 else ('light',B[0]+1)
ok=True
scen=[(None,0)]+[(i,s) for i in range(12) for s in (1,-1)]
for i,s in scen:
    c=[1.0]*12
    if i is not None:c[i]+=0.1*s
    res=run(c)
    exp=('none',0) if i is None else (('heavy' if s>0 else 'light'),i+1)
    if i==11 and False: pass
    if res!=exp and not (i==11 and res[0]=='12'): ok=False;print("fail",i,s,res)
print("strategy ok",ok)
