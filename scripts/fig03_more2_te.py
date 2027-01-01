from figstyle import *
from scipy.linalg import solve_discrete_lyapunov
a=0.8
def stats(c):
    A=np.array([[a,0],[c,a]]); S=solve_discrete_lyapunov(A,np.eye(2)); return A,S
def te_xy(c):
    A,S=stats(c); var_r=1+c**2*(S[0,0]-S[0,1]**2/S[1,1]); return 0.5*np.log2(var_r)
def mi0(c):
    A,S=stats(c); r=S[0,1]/np.sqrt(S[0,0]*S[1,1]); return -0.5*np.log2(1-r**2)
cs=np.linspace(0,1.5,100)
rng=np.random.default_rng(5); N=200000; est=[]
cd=[0.3,0.6,1.0,1.5]
for c in cd:
    x=np.zeros(N);y=np.zeros(N); e=rng.standard_normal((2,N))
    for t in range(N-1): x[t+1]=a*x[t]+e[0,t]; y[t+1]=a*y[t]+c*x[t]+e[1,t]
    def res(target,regs): 
        X=np.column_stack(regs); b=np.linalg.lstsq(X,target,rcond=None)[0]; return np.var(target-X@b)
    t_xy=0.5*np.log2(res(y[1:],[y[:-1]])/res(y[1:],[y[:-1],x[:-1]])); t_yx=0.5*np.log2(res(x[1:],[x[:-1]])/res(x[1:],[x[:-1],y[:-1]]))
    est.append((t_xy,t_yx)); print(c,'TE x->y',te_xy(c),t_xy,'TE y->x',t_yx,'MI0',mi0(c))
c0=1.0; A,S=stats(c0); ks=np.arange(-10,11); I=[]
for k in ks:
    if k>=0: cxy=(np.linalg.matrix_power(A,k)@S)[1,0]
    else: cxy=(np.linalg.matrix_power(A,-k)@S)[0,1]
    r=cxy/np.sqrt(S[0,0]*S[1,1]); I.append(-0.5*np.log2(1-r**2))
print('lagged MI peak at',ks[np.argmax(I)],max(I))
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].plot(cs,[te_xy(c) for c in cs],'k',label=r'$T_{X\to Y}$'); ax[0].plot(cs,0*cs,'r--',label=r'$T_{Y\to X}$'); ax[0].plot(cs,[mi0(c) for c in cs],'b-.',label=r'$I(X_t;Y_t)$')
ax[0].plot(cd,[e[0] for e in est],'ko',ms=4,mfc='none'); ax[0].plot(cd,[e[1] for e in est],'rs',ms=4,mfc='none')
ax[0].set_xlabel(r'coupling $c$'); ax[0].set_ylabel('bits'); ax[0].legend(fontsize=7.5,loc='upper left')
ax[1].plot(ks,I,'k-o',ms=3); ax[1].axvline(0,color='0.6',ls=':'); ax[1].set_xlabel(r'lag $k$ ($I(X_t;Y_{t+k})$, $c=1$)'); ax[1].set_ylabel('bits')
fig.tight_layout(); save(fig,'ch03_more2_te',params=dict(a=a,N=N))
