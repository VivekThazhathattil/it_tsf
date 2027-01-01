from figstyle import *
S=lambda fig,*a,**k:(fig.tight_layout(),save(fig,*a,**k))
from scipy.special import expit
# --- Hamming (7,4) perfect-code tiling
G=np.array([[1,0,0,0,1,1,0],[0,1,0,0,1,0,1],[0,0,1,0,0,1,1],[0,0,0,1,1,1,1]])
cw=np.array([(np.array(m)@G)%2 for m in np.ndindex(2,2,2,2)])
words=np.array(list(np.ndindex(*[2]*7)))
near=np.array([[np.sum(w!=c)<=1 for c in cw] for w in words]); assert (near.sum(1)==1).all()
owner=near.argmax(1); fig,ax=plt.subplots(figsize=(5.4,3.0))
M=np.zeros((16,8)); 
for k in range(16):
    ws=words[owner==k]; assert len(ws)==8; M[k,:]=k%2
from matplotlib.colors import ListedColormap
M=np.full((16,8),1.); M[:,0]=2
ax.pcolormesh(np.arange(9)-.5,np.arange(17)-.5,M,cmap=ListedColormap(['w','0.8','r']),vmin=0,vmax=2,edgecolors='k',linewidth=.4)
ax.set_ylim(15.5,-.5);ax.set_xlim(-.5,7.5);ax.set_yticks(range(0,16,3));ax.set_xticks(range(8))
ax.set_xlabel('error pattern: 0 = no flip, $j$ = bit $j$ flipped');ax.set_ylabel('codeword index')
S(fig,'ch09_hamming_tiling',params=dict(code='(7,4) Hamming',balls=16,cells=128))
# --- Fibonacci growth
F=[1,2]
for i in range(2,40): F.append(F[-1]+F[-2])
F=np.array(F,float); n=np.arange(len(F)); phi=(1+5**.5)/2
fig,(a1,a2)=plt.subplots(1,2,figsize=(6.8,2.9))
a1.plot(n,F/phi**n,'r-o',ms=3);a1.axhline(1,color='k',ls='--');a1.axhline(2/phi,color='b',ls=':');a1.set_xlim(0,39);a1.set_ylim(.9,1.3)
a1.set_xlabel('$n$');a1.set_ylabel(r'$F_n/\varphi^{\,n}$');a1.text(18,1.01,'$m=1$',fontsize=9);a1.text(18,1.245,'$M=2/\\varphi=1.236$',fontsize=9)
a2.plot(n[1:],np.log2(F[1:])/n[1:],'r-o',ms=3);a2.axhline(np.log2(phi),color='k',ls='--');a2.set_xlim(0,39);a2.set_ylim(.6,1.1)
a2.set_xlabel('$n$');a2.set_ylabel(r'$\frac{1}{n}\log_2F_n$ (bit)');a2.text(18,.65,r'$\log_2\varphi=0.6942$',fontsize=9)
S(fig,'ch09_fib',params=dict(phi=phi))
# --- BSC output support n=3
eps=.1; ys=np.array(list(np.ndindex(2,2,2))); lab=[''.join(map(str,y)) for y in ys]
p0=eps**ys.sum(1)*(1-eps)**(3-ys.sum(1)); p1=eps**(3-ys.sum(1))*(1-eps)**ys.sum(1)
fig,ax=plt.subplots(figsize=(5.4,2.9)); x=np.arange(8);ax.bar(x-.2,p0,.4,color='r',label='$x=000$');ax.bar(x+.2,p1,.4,color='b',label='$x=111$')
ax.set_yscale('log');ax.set_xticks(x);ax.set_xticklabels(lab);ax.set_xlabel('received word $y$');ax.set_ylabel(r'$\Pr(y\mid x)$');ax.set_ylim(5e-4,1);ax.legend(loc='upper center',ncol=2)
S(fig,'ch09_bscsupport',params=dict(eps=eps,n=3))
# --- continuous AEP: -1/n log2 f(X^n) for N(0,1)
rng=np.random.default_rng(3); T=20000; h=.5*np.log2(2*np.pi*np.e)
fig,ax=plt.subplots(figsize=(5.4,3.1))
for nn,c,ls_ in zip([1,10,100,1000],'krbg',LS):
    x=rng.standard_normal((T,nn)); v=(.5*np.log2(2*np.pi)+x**2/(2*np.log(2))).mean(1)
    ax.hist(v,bins=np.linspace(0,6,121),density=True,histtype='step',color=c,ls=ls_,label='$n=%d$'%nn)
ax.axvline(h,color='0.5',lw=.8);ax.set_xlim(0,5);ax.set_ylim(0,16);ax.set_xlabel(r'$-\frac{1}{n}\log_2 f(X^n)$ (bit)');ax.set_ylabel('density over trials');ax.legend()
S(fig,'ch09_caep',params=dict(trials=T,seed=3,h=h))
# --- Gauss-Markov chain: I(u(t);u(t+tau)) for OU signal
T_=1.; tau=np.logspace(-1.5,.8,100); I=-.5*np.log2(1-np.exp(-2*tau/T_))
rng=np.random.default_rng(5); N=1_000_000; a_=np.exp(-.3); 
fig,ax=plt.subplots(figsize=(5.4,3.1)); ax.semilogy(tau,I,'r-',label=r'$-\frac{1}{2}\log_2(1-\mathrm{e}^{-2\tau/T})$')
ax.semilogy(tau,np.exp(-2*tau/T_)/(2*np.log(2)),'b--',label=r'$\mathrm{e}^{-2\tau/T}/(2\ln2)$')
pts=[.3,.6,1.0,1.5]; est=[]
for t in pts:
    a=np.exp(-t); u=rng.standard_normal(N); w=a*u+np.sqrt(1-a*a)*rng.standard_normal(N)
    H2,_,_=np.histogram2d(u,w,bins=60,range=[[-4,4]]*2); p=H2/H2.sum(); px=p.sum(1,keepdims=True); py=p.sum(0,keepdims=True); m=p>0
    est.append((p[m]*np.log2(p[m]/(px@py)[m])).sum())
ax.semilogy(pts,est,'ko',label='binned estimate from $10^6$ samples');ax.set_xlabel(r'lag $\tau/T$');ax.set_ylabel(r'$I(u(t);u(t+\tau))$ (bit)');ax.set_xlim(0,4);ax.set_ylim(1e-3,3);ax.legend()
S(fig,'ch09_gmarkov',params=dict(N=N,seed=5,est=est,formula=[float(-.5*np.log2(1-np.exp(-2*t))) for t in pts]))
# --- quantisation can only lose information
rho=.8; K=1024; L=6; g=(np.arange(K)+.5)/K*2*L-L; dx=2*L/K
X_,Y_=np.meshgrid(g,g,indexing='ij'); f=np.exp(-(X_**2-2*rho*X_*Y_+Y_**2)/(2*(1-rho**2)))/(2*np.pi*np.sqrt(1-rho**2))*dx*dx; f/=f.sum()
Ns=2**np.arange(1,10); Iq=[]
for Nb in Ns:
    b=K//Nb; p=f.reshape(Nb,b,Nb,b).sum((1,3)); px=p.sum(1,keepdims=True); py=p.sum(0,keepdims=True); m=p>0
    Iq.append((p[m]*np.log2(p[m]/(px@py)[m])).sum())
fig,ax=plt.subplots(figsize=(5.4,3.1)); ax.semilogx(Ns,Iq,'r-o',ms=4);ax.axhline(-.5*np.log2(1-rho**2),color='k',ls='--')
ax.set_xlabel('cells per axis $N$ (partition refined by halving)');ax.set_ylabel(r'$I([X];[Y])$ (bit)');ax.set_ylim(0,.9)
ax.text(2.2,.76,r'$-\frac{1}{2}\log_2(1-\rho^2)=0.737$ bit',fontsize=9)
S(fig,'ch09_quantmi',params=dict(rho=rho,K=K,Iq=[float(i) for i in Iq]))
# --- saddle point: Gaussian input, different noise laws, equal variance; and binary input vs Gaussian noise
Kg=2**17; yg=np.linspace(-30,30,Kg,endpoint=False); dy=yg[1]-yg[0]
def hdiff(f): f=f/(f.sum()*dy); m=f>1e-300; return -(f[m]*np.log2(f[m])).sum()*dy
def conv(a,b): return np.fft.fftshift(np.fft.irfft(np.fft.rfft(np.fft.ifftshift(a))*np.fft.rfft(np.fft.ifftshift(b)),Kg))*dy
gauss=lambda s:np.exp(-yg**2/(2*s*s))/(s*np.sqrt(2*np.pi))
unif=lambda s:np.where(abs(yg)<=s*3**.5,1/(2*s*3**.5),0.)
lap=lambda s:np.exp(-abs(yg)*2**.5/s)*2**.5/(2*s)
snr_db=np.linspace(-10,20,16); res={k:[] for k in ['G','U','L','B']}
for sd in snr_db:
    P=1.; s=np.sqrt(P/10**(sd/10)); xg=gauss(np.sqrt(P))
    for k,nz in zip('GUL',[gauss,unif,lap]):
        z=nz(s); res[k].append(hdiff(conv(xg,z))-hdiff(z))
    z=gauss(s); yb=.5*(np.roll(z,int(round(1/dy)))+np.roll(z,-int(round(1/dy)))); res['B'].append(hdiff(yb)-hdiff(z))
fig,ax=plt.subplots(figsize=(5.4,3.3))
for k,c,ls_,l in [('U','r','--','Gaussian input, uniform noise'),('L','b','-.','Gaussian input, Laplace noise'),('G','k','-','Gaussian input, Gaussian noise'),('B','g',':','binary input, Gaussian noise')]:
    ax.plot(snr_db,res[k],c,ls=ls_,label=l)
ax.set_xlabel('SNR $P/\\sigma^2$ (dB)');ax.set_ylabel('mutual information (bit)');ax.set_xlim(-10,20);ax.set_ylim(0,4);ax.legend(loc='upper left')
S(fig,'ch09_saddle',params=dict(snr_db=list(snr_db),res={k:[float(v) for v in vs] for k,vs in res.items()}))
print({k:[round(float(v),3) for v in vs[::5]] for k,vs in res.items()}, [round(.5*np.log2(1+10**(s/10)),3) for s in snr_db[::5]])
# --- inequality (1-xy)^m <= 1-y+exp(-mx)
y=np.linspace(0,1,200); m=10; fig,ax=plt.subplots(figsize=(5.4,3.1))
for x,c in zip([.1,.3,.6],'rbk'):
    ax.plot(y,(1-x*y)**m,c,ls='-',label='$x=%.1f$: $(1-xy)^m$'%x);ax.plot(y,1-y+np.exp(-m*x),c,ls='--',label='$x=%.1f$: $1-y+\\mathrm{e}^{-mx}$'%x)
ax.set_xlabel('$y$');ax.set_ylabel('value ($m=10$)');ax.set_xlim(0,1);ax.set_ylim(0,1.1);ax.legend(fontsize=8,ncol=1,loc='upper right')
S(fig,'ch09_ineq',params=dict(m=m))
# --- Gibbs variational principle for a two-level system
q=np.linspace(1e-6,1-1e-6,500); hq=-q*np.log(q)-(1-q)*np.log(1-q); fig,ax=plt.subplots(figsize=(5.4,3.1))
for b,c,ls_ in [(.5,'b','--'),(1,'r','-'),(2,'k','-.')]:
    J=-b*q+hq-np.log(2); qs=np.exp(-b)/(1+np.exp(-b)); ax.plot(q,J,c,ls=ls_,label=r'$\beta=%g$'%b); ax.plot(qs,np.log((1+np.exp(-b))/2),c+'o',ms=5)
ax.set_xlabel(r'$q=Q(\text{upper level})$');ax.set_ylabel(r'$\mathbb{E}_Q\ln X-D(Q\|P)$ (nat)');ax.set_xlim(0,1);ax.set_ylim(-1.8,0);ax.legend(loc='lower center')
S(fig,'ch09_gibbs',params=dict(levels='U=0,1; P uniform; X=exp(-beta U)'))
# --- atom in the noise: output histogram of a 5-point constellation
rng=np.random.default_rng(7); n=1_000_000; pts=np.array([-1,-.5,0,.5,1.]); X=rng.choice(pts,n); Z=np.where(rng.random(n)<.1,0,.3*rng.standard_normal(n)); Y=X+Z
fig,ax=plt.subplots(figsize=(5.8,2.9)); ax.hist(Y,bins=np.arange(-2,2.0001,.01),weights=np.ones(n)/n/.01,color='k',histtype='step')
for p_ in pts: ax.axvline(p_,color='r',ls=':',lw=.7)
ax.set_xlim(-2,2);ax.set_xlabel('received $y$');ax.set_ylabel('density (bin width 0.01)');ax.set_ylim(0,4.5)
S(fig,'ch09_atom',params=dict(n=n,seed=7,sigma=.3,M=5))
print('done')
