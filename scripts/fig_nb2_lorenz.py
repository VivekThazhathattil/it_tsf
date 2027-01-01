import numpy as np, sys
sys.path.insert(0,'scripts')
import figstyle as fs
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
sig,b=10.,8/3
def F(t,s,r): x,y,z=s; return [sig*(y-x), x*(r-z)-y, x*y-b*z]
# ---- Lyapunov scan (vectorised RK4, one tangent vector, Benettin renormalisation)
rs=np.arange(0.5,330.5,1.0); N=len(rs)
def f(s,r):
    x,y,z=s; return np.array([sig*(y-x), x*(r-z)-y, x*y-b*z])
def jv(s,r,v):
    x,y,z=s; dx,dy,dz=v
    return np.array([sig*(dy-dx), (r-z)*dx-dy-x*dz, y*dx+x*dy-b*dz])
def step(s,v,r,h):
    k1=f(s,r); l1=jv(s,r,v)
    s2=s+h/2*k1; v2=v+h/2*l1; k2=f(s2,r); l2=jv(s2,r,v2)
    s3=s+h/2*k2; v3=v+h/2*l2; k3=f(s3,r); l3=jv(s3,r,v3)
    s4=s+h*k3; v4=v+h*l3; k4=f(s4,r); l4=jv(s4,r,v4)
    return s+h/6*(k1+2*k2+2*k3+k4), v+h/6*(l1+2*l2+2*l3+l4)
h=0.005; s=np.array([1.,1.,1.])[:,None]*np.ones((3,N)); s[0]+=0.1*np.sin(rs)
v=np.ones((3,N))/np.sqrt(3); acc=np.zeros(N); T=0
ntr=int(40/h); nrun=int(240/h)
for n in range(ntr+nrun):
    s,v=step(s,v,rs,h)
    if n%20==19:
        nv=np.sqrt((v**2).sum(0)); v/=nv
        if n>=ntr: acc+=np.log(nv)
lam=acc/(nrun*h)
print('lam at r=28:',lam[rs==28.5] if (rs==28.5).any() else None)
for r0 in [0.5,10.5,13.5,24.5,28.5,100.5,150.5,160.5,200.5,250.5,330.5]:
    i=np.argmin(abs(rs-r0)); print(rs[i],round(lam[i],3))
neg=rs[(lam>0.05)]; print('lam>0.05 r range', neg.min(), neg.max())
# windows
pos=lam>0.02; chg=np.where(np.diff(pos.astype(int))!=0)[0]; print('sign changes at r~',rs[chg])
# ---- attractor, ellipsoid, Lorenz map, lobes (r=28)
r=28.
sol=solve_ivp(F,[0,1100],[1,1,1],args=(r,),rtol=1e-10,atol=1e-12,dense_output=True)
t=np.arange(0,1100,0.01); X,Y,Z=sol.sol(t); m=t>20; X,Y,Z=X[m],Y[m],Z[m]
V=r*X**2+sig*Y**2+sig*(Z-2*r)**2
Vb=b**2*r**2*sig/(b-1)/1*0+ (b*r)**2*sig/(4*(b-1))  # placeholder
# V = r x^2 + sigma y^2 + sigma (z-2r)^2 ; dV/dt = -2 sigma ( r x^2 + y^2 + b (z-r)^2 - b r^2 )
Vmax=None
print('Vmax along orbit',V.max())
# bounding value: on boundary where r x^2+y^2+b(z-r)^2 = b r^2 -> maximise V there (numeric)
th=np.linspace(0,2*np.pi,2001)
# parametrise ellipsoid E0: r x^2+y^2+b(z-r)^2=b r^2
ph=np.linspace(0,np.pi,801); TH,PH=np.meshgrid(th,ph)
xx=np.sqrt(b*r**2/r)*np.sin(PH)*np.cos(TH); yy=np.sqrt(b*r**2)*np.sin(PH)*np.sin(TH); zz=r+np.sqrt(r**2)*np.cos(PH)
Vell=(r*xx**2+sig*yy**2+sig*(zz-2*r)**2).max(); print('Vell max (bound)',Vell)
print('lobe fraction x>0 :',(X>0).mean(), ' time in x>0:', (X>0).sum()*0.01)
# dwell: number of loops in each lobe between sign changes of x
sg=np.sign(X); idx=np.where(np.diff(sg)!=0)[0]
zmax=[]; 
from scipy.signal import argrelmax
im=argrelmax(Z)[0]; zm=Z[im]
loops=[]; cur=sg[0]; c=0
# count local maxima of z per lobe visit
sgm=np.sign(X[im]); runs=[]; k=1
for i in range(1,len(sgm)):
    if sgm[i]==sgm[i-1]: k+=1
    else: runs.append((sgm[i-1],k)); k=1
runs.append((sgm[-1],k)); rp=np.array([k for s_,k in runs if s_>0]); rn=np.array([k for s_,k in runs if s_<0])
print('mean loops per visit: right',rp.mean(),'left',rn.mean(),'max',rp.max(),rn.max(), 'n visits',len(runs))
print('first 40 visits (sign,loops):',runs[:40])
tt=np.arange(0,1100,0.01)[m]
print('first 30 time units: frac x>0', (X[:3000]>0).mean())
# KY
l1,l3=0.906,-14.57; print('D_KY',2+l1/abs(l3))
fig,ax=plt.subplots(1,3,figsize=(11.5,3.4),gridspec_kw=dict(wspace=0.4))
ax[0].plot(X[:40000],Z[:40000],'k',lw=0.3)
ax[0].plot(xx[400,:],zz[400,:],'r--') if False else None
# ellipsoid trapping region (cross-section y=0 of E0)
xe=np.linspace(-np.sqrt(Vell/r),np.sqrt(Vell/r),600); dz=np.sqrt(np.maximum((Vell-r*xe**2)/sig,0))
ax[0].plot(xe,2*r+dz,'r--',lw=1); ax[0].plot(xe,2*r-dz,'r--',lw=1)
ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$z$')
ax[1].semilogy(t[m][:20000]-20,V[:20000],'k',lw=0.6); ax[1].axhline(Vell,color='r',ls='--'); ax[1].set_xlabel('$t$'); ax[1].set_ylabel('$V$')
ax[2].plot(zm[:-1],zm[1:],'k.',ms=1.5); ax[2].plot([zm.min(),zm.max()],[zm.min(),zm.max()],'r--',lw=0.8)
ax[2].set_xlabel('$z_n$ (n-th maximum of $z$)'); ax[2].set_ylabel('$z_{n+1}$')
fs.save(fig,'ch23_note_lorenzgeom',source_data=['Lorenz r=28 integrated with DOP853/RK45 rtol1e-10'],params=dict(r=r,sigma=sig,b=b))
fig,ax=plt.subplots(1,2,figsize=(10,3.3))
ax[0].plot(rs,lam,'k',lw=0.9); ax[0].axhline(0,color='r',ls='--',lw=0.8); ax[0].set_xlabel('$r$'); ax[0].set_ylabel('largest Lyapunov exponent $\\lambda_1$')
ax[1].plot(rs,lam,'k',lw=1.0); ax[1].axhline(0,color='r',ls='--',lw=0.8); ax[1].set_xlim(0,60); ax[1].set_ylim(-1.2,1.2); ax[1].set_xlabel('$r$'); ax[1].set_ylabel('$\\lambda_1$')
fs.save(fig,'ch23_note_lorenzscan',source_data=['RK4 vectorised Benettin scan'],params=dict(h=h,T=nrun*h))
np.savez('notes/onenote/nb2_lorenzscan.npz',rs=rs,lam=lam)
