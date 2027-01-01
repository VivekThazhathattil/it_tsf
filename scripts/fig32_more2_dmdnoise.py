"""ch32 more2: bias of DMD eigenvalue modulus with sensor noise; standard DMD vs forward-backward vs total-least-squares."""
from figstyle import *
rng=np.random.default_rng(2); m=8; dt=0.01; r0=0.999; om=2*np.pi*5*dt; nt=300   # exact discrete eigenvalue r0 e^{+-i om}
Q=np.linalg.qr(rng.standard_normal((m,2)))[0]
def clean():
    z=np.exp(1j*om*np.arange(nt))*r0**np.arange(nt); return Q@np.vstack([z.real,z.imag])
P=(clean()[:,:-1]**2).sum(0).mean()/2
def data(sig):
    s=np.zeros((2,nt)); z=np.exp(1j*om*np.arange(nt))*r0**np.arange(nt)*1.0
    s[0]=z.real; s[1]=z.imag; return Q@s+sig*rng.standard_normal((m,nt))
def stdA(X1,X2,r=2):
    U,s,Wh=np.linalg.svd(X1,full_matrices=False); U,s,Wh=U[:,:r],s[:r],Wh[:r]
    return U.conj().T@X2@Wh.conj().T/s
def dmd(Y,kind,r=2):
    X1,X2=Y[:,:-1],Y[:,1:]
    if kind=='tls':
        Vh=np.linalg.svd(np.vstack([X1,X2]),full_matrices=False)[2]; V=Vh[:r].conj().T; Pj=V@V.conj().T
        return np.linalg.eigvals(stdA(X1@Pj,X2@Pj,r))
    if kind=='fb':
        U=np.linalg.svd(np.hstack([X1,X2]),full_matrices=False)[0][:,:r]; Xf=U.conj().T@X1; Xb=U.conj().T@X2
        from scipy.linalg import sqrtm
        Af=Xb@np.linalg.pinv(Xf); Ab=Xf@np.linalg.pinv(Xb); return np.linalg.eigvals(sqrtm(Af@np.linalg.inv(Ab)))
    return np.linalg.eigvals(stdA(X1,X2,r))
sigs=np.array([0.0,0.02,0.05,0.1,0.2,0.3,0.5]); res={k:[] for k in ['std','fb','tls']}
for sg in sigs:
    for k in res:
        v=[]
        for _ in range(20):
            e=dmd(data(sg),k); v.append(abs(e[np.argmax(e.imag)]))
        res[k].append(np.mean(v))
res={k:np.array(v) for k,v in res.items()}
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
x=sigs**2/P
ax[0].plot(x,res['std'],'ko',label='standard DMD');ax[0].plot(x,res['fb'],'rs',mfc='none',label='forward-backward');ax[0].plot(x,res['tls'],'b^',mfc='none',label='total least squares')
xx=np.linspace(0,x.max(),100);ax[0].plot(xx,r0/(1+xx),'k-',lw=0.8,label=r'prediction $r_0/(1+\sigma^2/P)$');ax[0].axhline(r0,color='gray',ls=':',lw=0.8)
ax[0].set_xlabel(r'noise-to-signal ratio $\sigma^2/P$');ax[0].set_ylabel(r'$|\hat\lambda|$');ax[0].set_ylim(0.55,1.32);ax[0].legend(fontsize=7,loc='upper right')
al=lambda r: -np.log(r)/dt
ax[1].semilogx(x[1:],al(res['std'][1:]),'ko',label='standard DMD');ax[1].semilogx(x[1:],al(res['fb'][1:]),'rs',mfc='none',label='forward-backward');ax[1].semilogx(x[1:],al(res['tls'][1:]),'b^',mfc='none',label='total least squares')
ax[1].axhline(al(r0),color='gray',ls=':');ax[1].set_xlabel(r'noise-to-signal ratio $\sigma^2/P$');ax[1].set_ylabel(r'decay rate $-\ln|\hat\lambda|/\Delta t$ (s$^{-1}$)');ax[1].set_yscale('symlog',linthresh=1);ax[1].set_ylim(-3,150);ax[1].legend(fontsize=7)
fig.tight_layout();save(fig,'ch32_more2_dmdnoise',params=dict(m=m,dt=dt,r0=r0,f=5,nt=nt))
print('true decay',al(r0));print(np.c_[x,res['std'],res['fb'],res['tls'],r0/(1+x)].round(4))
