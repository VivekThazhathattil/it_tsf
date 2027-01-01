"""ch23 round-5: max-entropy (Burg) extension, logistic Lyapunov scan, recurrence plots, non-normal growth."""
import numpy as np, figstyle as fs
from scipy.linalg import toeplitz, expm, solve_continuous_lyapunov
plt = fs.plt
# (A) maximum-entropy extension
r0,r1,r2=1.0,0.8,0.5
T3=toeplitz([r0,r1,r2]); a=np.linalg.solve(T3[:2,:2],[r1,r2]); s2=r0-a@[r1,r2]; r3s=a@[r2,r1]
print('--- A: a1,a2',a,'sigma2_2 %.4f r3* %.4f'%(s2,r3s))
r3g=np.linspace(-0.5,0.95,3000); sig=[]; ok=[]
d3=np.linalg.det(T3)
for r3 in r3g:
    T4=toeplitz([r0,r1,r2,r3]); ev=np.linalg.eigvalsh(T4); ok.append(ev.min()>0); sig.append(np.linalg.det(T4)/d3)
ok=np.array(ok); sig=np.array(sig); lo,hi=r3g[ok].min(),r3g[ok].max(); print('PD range of r3: [%.4f, %.4f]'%(lo,hi),'max sigma3^2 %.4f at r3=%.4f'%(sig[ok].max(),r3g[ok][np.argmax(sig[ok])]))
for r3 in [0.0,r3s,0.45]:
    T4=toeplitz([r0,r1,r2,r3]); ph=np.linalg.solve(T4[:3,:3],[r1,r2,r3]); s3=r0-ph@[r1,r2,r3]; print('r3=%.4f sigma3^2=%.4f phi33=%.4f  entropy-rate bound 0.5 log2(2 pi e s) = %.4f bit'%(r3,s3,ph[2],0.5*np.log2(2*np.pi*np.e*s3)))
print('h(max-ent) per sample bits: %.4f ; white noise unit var: %.4f'%(0.5*np.log2(2*np.pi*np.e*s2),0.5*np.log2(2*np.pi*np.e)))
w=np.linspace(0,np.pi,400)
def spec(r3):
    T4=toeplitz([r0,r1,r2,r3]); ph=np.linalg.solve(T4[:3,:3],[r1,r2,r3]); s3=r0-ph@[r1,r2,r3]
    A=1-sum(ph[k]*np.exp(-1j*w*(k+1)) for k in range(3)); return s3/np.abs(A)**2
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
ax[0].plot(r3g[ok],sig[ok],'k-'); ax[0].axhline(s2,color='r',ls='--',label='$\\sigma_2^2=%.3f$'%s2); ax[0].axvline(r3s,color='b',ls='-.',label='$r_3^\\star=%.3f$'%r3s)
ax[0].set_xlabel('lag-3 autocorrelation $r_3$'); ax[0].set_ylabel('prediction error variance $\\sigma_3^2$'); ax[0].set_ylim(0,0.38); ax[0].legend(fontsize=7,loc='upper center',ncol=2)
for r3,c,ls,lab in [(0.0,'r','--','$r_3=0$'),(r3s,'k','-','$r_3=r_3^\\star$ (max entropy)'),(0.45,'b','-.','$r_3=0.45$')]:
    ax[1].semilogy(w,spec(r3),color=c,ls=ls,label=lab)
ax[1].set_xlabel('frequency $\\omega$ (rad per sample)'); ax[1].set_ylabel('AR(3) spectrum $S(\\omega)$'); ax[1].legend(fontsize=8)
fig.tight_layout(); fs.save(fig,'ch23_more5_maxent',params=dict(r=[r0,r1,r2]))
# (B) logistic Lyapunov
print('--- B')
rs=np.linspace(2.8,4,1200); lam=[]; pts=[]
for r in rs:
    x=0.3
    for _ in range(500): x=r*x*(1-x)
    s=0; P=[]
    for i in range(3000):
        x=r*x*(1-x); s+=np.log(abs(r*(1-2*x)))
        if i<120: P.append(x)
    lam.append(s/3000); pts.append(P)
lam=np.array(lam)
for r in [3.2,3.5,3.7,3.83,3.9,4.0]:
    x=0.3
    for _ in range(1000): x=r*x*(1-x)
    s=0
    for _ in range(200000): x=r*x*(1-x); s+=np.log(abs(r*(1-2*x)))
    print('r=%.2f lambda=%.4f'%(r,s/200000))
fig,ax=plt.subplots(2,1,figsize=(5.2,5),sharex=True)
for r,P in zip(rs[::2],pts[::2]): ax[0].plot([r]*len(P),P,'k,')
ax[0].set_ylabel('orbit points $x$')
ax[1].plot(rs,lam,'k-',lw=0.7); ax[1].axhline(0,color='r',ls='--'); ax[1].set_ylim(-1.5,0.8); ax[1].set_xlabel('control parameter $r$'); ax[1].set_ylabel('Lyapunov exponent $\\lambda$ (nat per step)')
fig.tight_layout(); fs.save(fig,'ch23_more5_lyapscan',params=dict(note='3000 iterations per r'))
# (C) recurrence plots
print('--- C')
N=300; rng=np.random.default_rng(3)
t=np.arange(N); xs=np.sin(2*np.pi*t/40); xl=np.zeros(N); xl[0]=0.3
for i in range(1,N): xl[i]=4*xl[i-1]*(1-xl[i-1])
xn=rng.uniform(0,1,N)
def emb(x,m,tau): n=len(x)-(m-1)*tau; return np.stack([x[i*tau:i*tau+n] for i in range(m)],1)
def rp(x,m,tau,rr=0.1):
    E=emb(x,m,tau); D=np.linalg.norm(E[:,None]-E[None],axis=2); eps=np.quantile(D,rr); return D<=eps
def rqa(R,lmin=2):
    n=len(R); tot=R.sum()-n; diag=0
    for k in range(1,n):
        d=np.diagonal(R,k).astype(int); run=0
        for v in np.r_[d,0]:
            if v: run+=1
            else:
                if run>=lmin: diag+=run
                run=0
    return (tot/(n*n-n)), 2*diag/tot
res={}
for nm,x,tau in [('sine',xs,10),('logistic',xl,1),('noise',xn,1)]:
    R=rp(x,3,tau); rr,det=rqa(R); res[nm]=R; print(nm,'size',R.shape,'RR=%.3f DET=%.3f'%(rr,det))
fig,ax=plt.subplots(1,3,figsize=(7.6,2.9))
for a_,(nm,lab) in zip(ax,[('sine','(a) sine'),('logistic','(b) logistic map, $r=4$'),('noise','(c) uniform noise')]):
    a_.imshow(res[nm],origin='lower',cmap='gray_r',interpolation='nearest'); a_.set_xlabel('time index $i$'); a_.set_title(lab,fontsize=9) if False else a_.text(0.5,1.02,lab,transform=a_.transAxes,ha='center',fontsize=8)
ax[0].set_ylabel('time index $j$')
fig.tight_layout(); fs.save(fig,'ch23_more5_recur',params=dict(N=N,m=3,recurrence_rate=0.1))
# (D) non-normal growth
print('--- D')
ts=np.linspace(0,8,801); fig,ax=plt.subplots(figsize=(5.2,3.3))
for aa,c,ls in zip([0,5,20],'krb',fs.LS):
    A=np.array([[-1,aa],[0,-2]]); g=[np.linalg.norm(expm(A*t),2) for t in ts]; i=int(np.argmax(g)); print('a=%g max ||e^At|| %.3f at t=%.2f ; ||e^At|| at t=8: %.3e'%(aa,g[i],ts[i],g[-1]))
    ax.semilogy(ts,g,color=c,ls=ls,label='$a=%g$'%aa)
    P=solve_continuous_lyapunov(A,-np.eye(2)); print('  stationary cov (unit white forcing) diag',np.diag(P),'trace',np.trace(P))
ax.semilogy(ts,np.exp(-ts),'g:',label='$e^{-t}$ (slowest eigenmode)'); ax.set_ylim(1e-4,50)
ax.set_xlabel('time $t$'); ax.set_ylabel('largest amplification $\\|e^{At}\\|$'); ax.legend(fontsize=8)
fig.tight_layout(); fs.save(fig,'ch23_more5_nonnormal',params=dict(A='[[-1,a],[0,-2]]'))
