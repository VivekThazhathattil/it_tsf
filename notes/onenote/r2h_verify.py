# Verification numbers for batch r2h (ch29-ch32 round-2 questions). Run: python notes/onenote/r2h_verify.py <section>
import numpy as np, sys
from scipy import integrate, optimize
sec=sys.argv[1] if len(sys.argv)>1 else 'all'
def on(s): return sec in ('all',s)
if on('p1'):  # ch29: Poisson pressure of Gaussian k^-5/3 field, spectrum slope
    N=128; rng=np.random.default_rng(1)
    k1=np.fft.fftfreq(N,1/N); kx,ky,kz=np.meshgrid(k1,k1,k1,indexing='ij'); k2=kx**2+ky**2+kz**2; k=np.sqrt(k2); k2[0,0,0]=1
    amp=np.where((k>0)&(k<N/3),k**(-11/6)*np.exp(-(k/(N/3))**8),0)  # E(k)~k^2*amp^2 ~ k^-5/3
    uh=[amp*(rng.normal(size=(N,N,N))+1j*rng.normal(size=(N,N,N))) for _ in range(3)]
    kv=[kx,ky,kz]; div=sum(kv[i]*uh[i] for i in range(3))/k2
    uh=[uh[i]-kv[i]*div for i in range(3)]
    u=[np.fft.ifftn(c).real for c in uh]; s=[x.std() for x in u]; u=[x/s[0] for x in u]  # same scale
    u=[x*1.0 for x in u]
    uf=[np.fft.fftn(x) for x in u]
    rhs=0
    for i in range(3):
        for j in range(3):
            rhs=rhs+kv[i]*kv[j]*np.fft.fftn(u[i]*u[j])  # -k_i k_j (ui uj)^ -> lap p = -d_i d_j(uiuj); p^ = -(k_i k_j (uiuj)^)/k^2 *(-1)...
    ph=rhs/k2  # -k^2 p^ = -(i k_i)(i k_j)(uiuj)^ = k_i k_j (uiuj)^ ... => p^ = -k_ik_j(.)/k^2 ; sign irrelevant for spectrum
    ph[0,0,0]=0
    kb=np.rint(k).astype(int); 
    Ep=np.bincount(kb.ravel(),weights=(np.abs(ph)**2).ravel()); Eu=np.bincount(kb.ravel(),weights=sum(np.abs(c)**2 for c in uf).ravel())
    kk=np.arange(len(Ep)); m=(kk>=4)&(kk<=14)
    print('slope E_u',np.polyfit(np.log(kk[m]),np.log(Eu[m]/(4*np.pi*kk[m]**2+1e-30)*kk[m]**2),1)[0])
    print('slope E_p',np.polyfit(np.log(kk[m]),np.log(Ep[m]),1)[0],' (shell sums of |p|^2 ~ k^2*E_p => E_p slope=this)')
    ur=np.sqrt(sum((x**2).mean() for x in u)/3); pr=np.fft.ifftn(ph).real.std()
    print('p_rms/u_rms^2 (Gaussian field)',pr/ur**2)
if on('h1'):  # ch29: Heisenberg closure constant
    kap=0.4
    for kap in (0.3,0.4,0.5):
        C=(8/(9*kap))**(2/3); print('kappa',kap,'C_K',C)
    # numeric check of integrals
    C=1.7;eps=1.
    E=lambda p:C*eps**(2/3)*p**(-5/3)
    k=3.0
    nu=integrate.quad(lambda p:np.sqrt(E(p)/p**3),k,np.inf)[0]; I=integrate.quad(lambda p:p**2*E(p),0,k)[0]
    print('nu_t*k^{4/3}/(sqrt(C)eps^{1/3})',nu*k**(4/3)/(np.sqrt(C)*eps**(1/3)),'(=3/4)', 'I/(C k^{4/3} 3/4)',I/(C*k**(4/3)*0.75))
if on('c1'):  # ch29: Corrsin scale in the log layer
    kap=0.41
    for yp in (100,1000,1e4,1e5): 
        print('y+',yp,'L_C+',kap*yp,'eta+',(kap*yp)**0.25,'ratio',(kap*yp)**0.75)
if on('f1'):  # ch29 Pope model flux
    def pope(Rl):
        # solve L/eta from Re_lambda via model: use scan; define spectrum in eta units with L/eta=Lr
        cL,ce,be,p0,C=6.78,0.4,5.2,2.0,1.5
        def spec(k,Lr): # k in units of 1/eta, eps=nu=1 -> eta=1
            x=k*Lr
            fL=(x/np.sqrt(x*x+cL))**(5/3+p0); fe=np.exp(-be*(((k)**4+ce**4)**0.25-ce))
            return C*k**(-5/3)*fL*fe
        return spec
    spec=pope(0)
    for Lr in (1e2,1e3,1e4):
        E=lambda k:spec(k,Lr)
        kmax=60
        D=lambda k:2*k*k*E(k)
        tot=integrate.quad(D,1e-6,kmax,limit=400,points=[1/Lr,10/Lr,0.01,0.1])[0]
        u2=2/3*integrate.quad(E,1e-8,kmax,limit=400,points=[1/Lr,10/Lr,0.01,0.1])[0]
        # normalise: epsilon=1 nu=1 => D should integrate to eps=1 ; Re_lambda from u'^2 and eps=15 nu u'^2/lam^2
        lam=np.sqrt(15*u2); Rl=np.sqrt(u2)*lam
        print('L/eta',Lr,'int D=',tot,'Re_lam',Rl)
        for kc in (0.01,0.05,0.1,0.2,0.5,1.0,2.0):
            kk=np.logspace(-6,np.log10(kc),4000)
            Dk=D(kk); frac=np.trapz(Dk*kk,np.log(kk)) # int D dk
            # flux Pi(kc)=eps - int_0^kc D
            print('  k eta=%.2f  cum.diss=%.4f  Pi/eps=%.4f'%(kc,frac/tot,1-frac/tot))
if on('d1'):  # ch29: general-d third order law factor; 2D
    for d in (2,3):
        print(d,'S_LLL/eps r =',-12/(d*(d+2)))
if on('g1'):  # ch29 2D friction scale and Ekman
    for eps,mu in ((1e-4,1e-2),(1e-3,2e-2),(1e-5,1e-3)):
        print('eps',eps,'mu',mu,'L_mu=(eps/mu^3)^0.5=',np.sqrt(eps/mu**3),'m; time 1/mu',1/mu)
if on('s1'):  # ch29 homogeneous shear
    b12=0.15; Pe=1.8
    print('P/(kS)=2|b12|=',2*b12,'eps/(kS)=',2*b12/Pe,'S*=Sk/eps=',Pe/(2*b12),'growth rate (1/k)dk/dt /S=',(Pe-1)*2*b12/Pe)
if on('f2'):
    cL,ce,be,p0,C=6.78,0.4,5.2,2.0,1.5; Lr=1e4
    E=lambda k:C*k**(-5/3)*((k*Lr)/np.sqrt((k*Lr)**2+cL))**(5/3+p0)*np.exp(-be*((k**4+ce**4)**0.25-ce))
    tot=integrate.quad(lambda k:2*k*k*E(k),1e-8,60,limit=400,points=[1e-3,1e-2,0.1,1])[0]
    g=lambda kc:integrate.quad(lambda k:2*k*k*E(k),1e-8,kc,limit=400,points=[1e-3,1e-2,0.1])[0]/tot-0.5
    print('k eta at half dissipation',optimize.brentq(g,0.05,2))
if on('q1'):  # ch30: Q-criterion examples
    G=1.0;
    # simple shear u=(s y,0): grad = [[0,s],[0,0]]
    A=np.array([[0,1.],[0,0]]); S=(A+A.T)/2;O=(A-A.T)/2
    print('simple shear Q=',0.5*(np.sum(O*O)-np.sum(S*S)),'|omega|=',1)
    # Lamb-Oseen u_theta=G/(2 pi r)(1-exp(-r^2/rc^2)); Q(r)=0.5(|O|^2-|S|^2) ; for 2-D flow Q = 0.5(omega^2/2 - 2*(...))
    rc=1.0
    r=np.linspace(0.05,4,400)
    ut=lambda r:G/(2*np.pi*r)*(1-np.exp(-r**2/rc**2))
    dut=lambda r:(ut(r+1e-6)-ut(r-1e-6))/2e-6
    om=dut(r)+ut(r)/r; sh=r*(dut(r)-ut(r)/r) ; # strain rate component S_r,theta*2? s = r d(u/r)/dr = du/dr - u/r
    # |S|^2=2*(S_rt^2)*... S_rt=0.5*sh -> sum S_ij S_ij = 2*S_rt^2 ; |O|^2 sum = 2*(om/2)^2
    Q=0.5*(2*(om/2)**2-2*(sh/2)**2)
    rz=r[np.where(np.diff(np.sign(Q)))[0]]
    print('Lamb-Oseen Q>0 for r <',rz,' rc=1; ratio r_Q0/rc=',rz/rc)
    # exact: Q=0 at 1 - ... solve numeric: omega=-(sh) when? 
if on('t1'):  # ch30: TNTI area argument and entrainment
    for Re in (1e3,1e4,1e5):
        Lr=Re**0.75
        print('Re',Re,'L/eta',Lr,'u_eta/u',Re**-0.25,'area ratio D=7/3',Lr**(1/3),'product',Re**-0.25*Lr**(1/3))
if on('e1'):  # ch30: entrance length
    for Re in (1e4,1e5,1e6):
        print('Re',Re,'4.4Re^1/6',4.4*Re**(1/6),'BL-estimate',(0.5/0.37)**1.25*Re**0.25,'laminar 0.05Re',0.05*Re)
    # solve delta(x)=D/2 with 0.37 x Re_x^-1/5: x^(4/5)=D/2/(0.37) (U/nu)^(1/5)
if on('b1'):  # Borda-Carnot
    for beta in (1/1.5,0.5,1/3):
        print('A1/A2',beta,'Cp ideal 2b(1-b)=',2*beta*(1-beta),' Bernoulli (no loss)=',1-beta**2,'loss coef (1-b)^2 on U1^2/2=',(1-beta)**2)
if on('r1'):  # Rossiter
    kap=0.57;
    for M in (0.3,0.6,0.8):
        print('M',M,[round((m-0.25)/(M+1/kap),3) for m in (1,2,3,4)])
    L=0.1;U=0.6*340
    print('L=0.1m, M=0.6, f_m (Hz)',[round(U/L*(m-0.25)/(0.6+1/kap)) for m in (1,2,3)])
if on('w1'):  # ch31 wind profile
    for z0 in (0.0002,0.03,0.3,1.0):
        r=np.log(100/z0)/np.log(10/z0); print('z0',z0,'u100/u10 log',r,'power ratio u^3',r**3)
    print('power law 1/7',10**(1/7),(10**(1/7))**3)
    # fit alpha for log law: alpha=ln(r)/ln(10)
    for z0 in (0.0002,0.03,0.3,1.0):
        r=np.log(100/z0)/np.log(10/z0); print('z0',z0,'alpha eff',np.log(r)/np.log(10))
    # with displacement d=10 for z0=1: heights above d
    z0=1.0;d=10; print('d=10, z0=1 (10m->100m at hub 100m, ref 30m)', np.log((100-d)/z0)/np.log((30-d)/z0))
    # friction velocity from 10 m wind speed 6 m/s z0=0.03
    print('u*',0.4*6/np.log(10/0.03),'u100',6*np.log(100/0.03)/np.log(10/0.03))
if on('k1'):  # Heskestad
    g=9.81;cp=1.0;rho=1.2;T=293.
    c1=9.1*(T/(g*cp**2*rho**2))**(1/3); c2=3.4*(g/(cp*rho*T))**(1/3); print('constants',c1,c2)
    for Q,D in ((1000,1.13),(100,0.36),(5000,2.5)):
        Lf=0.235*Q**0.4-1.02*D; z0=-1.02*D+0.083*Q**0.4
        print('Q kW',Q,'D',D,'flame height',Lf,'virtual origin z0',z0)
        for z in (3,5,10):
            if z>Lf:
                Qc=0.7*Q; dz=z-z0
                print('  z',z,'dT',25*Qc**(2/3)*dz**(-5/3),'u',1.0*Qc**(1/3)*dz**(-1/3))
if on('j1'):  # jet flame length
    # Z_c(x)=B d_eff/x ; flame tip where Z=Zst
    for name,Zst,rr in (('methane',0.055,0.55),('propane',0.06,1.52),('hydrogen',0.028,0.07)):
        for B in (5.0,):
            d_eff=np.sqrt(rr); print(name,'Zst',Zst,'L_f/d = B*sqrt(rho_j/rho_a)/Zst =',B*d_eff/Zst)
if on('i1'):  # internal waves
    N=0.01
    for r in (0.1,0.5,0.9):
        th=np.arcsin(r); print('omega/N',r,'angle of phase lines w.r.t. horizontal? k-vector angle to vertical (cos theta=omega/N)',np.degrees(np.arccos(r)),'rays to horizontal',np.degrees(np.arcsin(r)))
    # critical slope: bottom slope = ray slope when sin(alpha)=omega/N ; for M2 omega=1.4e-4, N=1e-3
    om=1.4052e-4
    for N in (1e-3,3e-3,1e-2): print('M2, N',N,'ray angle deg',np.degrees(np.arcsin(om/N)))
    # group velocity magnitude: cg = (N/k) sin... for N=0.01, k=2pi/100 m : cg = N*sin(theta)/K? cg_mag = (omega/ K)*sqrt(N^2-omega^2)/omega... 
    N=0.01; lam=100.; K=2*np.pi/lam; om=0.5*N; cg=(N**2-om**2)**0.5*np.sin(0)  # placeholder
    cphase=om/K; print('phase speed',cphase,'|cg|=',np.sqrt(N**2-om**2)*np.sqrt(om**0)/K*om/om*np.sqrt(1)/1 )
if on('s2'):  # Simpson-Hunter
    g=9.81;al=2e-4;Q=100;rho=1025;cp=4000
    B0=g*al*Q/(rho*cp); print('B0',B0)
    for em,CD in ((0.003,0.0025),(0.004,0.003),(0.002,0.0025)):
        x=2*em*CD/B0; print('eps_m',em,'CD',CD,'h/U^3 crit',x,'log10',np.log10(x))
    h=40; U=0.5; print('h/U^3 for 40 m, 0.5 m/s',h/U**3,np.log10(h/U**3)); h=80;U=0.3; print('80 m 0.3 m/s',h/U**3,np.log10(h/U**3))
if on('x1'):  # gas exchange
    for u in (3,7,11):
        k660=0.31*u**2; print('u10',u,'k660 cm/h',k660,'m/day',k660*0.24)
    for Sc in (660,1000,2000): print('Sc',Sc,'k/k660 (Sc^-1/2)',(Sc/660)**-0.5,'(Sc^-2/3)',(Sc/660)**(-2/3))
    # CO2 in seawater 20C Sc~660, O2 ~ 530 ; time to equilibrate mixed layer h=50 m with k=10 cm/h -> tau = h/k
    print('tau days for h=50,k=15.2cm/h',50/(15.2e-2*24))
if on('y1'):  # dense gas slumping
    gp=9.81*0.5;V=1000.;Fr=1.0;R0=np.sqrt(V/(np.pi*5.))
    k=Fr*np.sqrt(gp*V/np.pi)
    for t in (10,30,60,120,300):
        R=np.sqrt(R0**2+2*k*t); print('t',t,'R',R,'h',V/(np.pi*R**2),'g\' h',gp*V/(np.pi*R**2))
if on('rw'):  # ch31 random walk with K(z)=kappa u* z, reflecting at z=0.. use K=k u* (z+z0) in [0,h], reflecting walls
    rng=np.random.default_rng(3); kap=0.4;us=1.0;z0=0.02;h=1.0;N=40000;dt=2e-3;T=40.
    K=lambda z:kap*us*(z+z0); dK=kap*us
    for name,drift in (('naive (no drift)',False),('with dK/dz drift',True)):
        z=rng.uniform(0,h,N)
        for n in range(int(T/dt)):
            z=z+(dK*dt if drift else 0)+np.sqrt(2*K(z)*dt)*rng.normal(size=N)
            z=np.where(z<0,-z,z); z=np.where(z>h,2*h-z,z)
        hist=np.histogram(z,bins=5,range=(0,h))[0]/N*5
        print(name,'normalised concentration in 5 layers (bottom->top):',np.round(hist,3),' fraction in lowest 2%:',np.mean(z<0.02))
if on('rk'):  # ch32 stability limits
    def lim(R,axis):
        lo=0.0
        # largest s such that |R(i s)|<=1 (axis=imag) or |R(-s)|<=1 (real)
        ss=np.linspace(1e-3,6,60000)
        z=1j*ss if axis=='imag' else -ss+0j
        ok=np.abs(R(z))<=1+1e-12
        bad=np.where(~ok)[0]
        return ss[bad[0]] if len(bad) else np.inf
    RK4=lambda z:1+z+z**2/2+z**3/6+z**4/24
    RK3=lambda z:1+z+z**2/2+z**3/6
    RK2=lambda z:1+z+z**2/2
    FE=lambda z:1+z
    for nm,R in (('FE',FE),('RK2',RK2),('RK3',RK3),('RK4',RK4)): print(nm,'imag',lim(R,'imag'),'real',lim(R,'real'))
    # AB2 roots: xi^2-(1+1.5z)xi+0.5z=0
    def ab2(z): 
        r=np.roots([1,-(1+1.5*z),0.5*z]); return max(abs(r))
    for ax in ('imag','real'):
        ss=np.linspace(1e-3,3,30000); 
        bad=[s for s in ss if ab2(1j*s if ax=='imag' else -s)>1+1e-12]; print('AB2',ax,bad[0] if bad else None)
    # Wray 3-step low-storage RK3 (Spalart-Moser-Rogers) real limit/imag limit via polynomial same as RK3 classic? skip
    # CFL for 2nd-order central advection + RK4 with dx: max |lambda|=1/dx*u -> dt<=2.83 dx/u ; diffusion: lambda=-4nu/dx^2 -> dt<=2.785*dx^2/(4nu)
    print('RK4 CFL(central)=',2.828,' diff limit dt nu/dx^2 =',2.785/4)
if on('tg'):  # 3D Taylor-Green pseudo-spectral
    import time
    def run(N,Re=1600.,tend=10.,dt=0.02):
        k1=np.fft.fftfreq(N,1/N); kx,ky,kz=np.meshgrid(k1,k1,k1,indexing='ij'); k2=kx**2+ky**2+kz**2; k2i=np.where(k2==0,1,k2)
        mask=(np.abs(kx)<N/3)&(np.abs(ky)<N/3)&(np.abs(kz)<N/3)
        x=np.arange(N)*2*np.pi/N; X,Y,Z=np.meshgrid(x,x,x,indexing='ij')
        u=np.sin(X)*np.cos(Y)*np.cos(Z); v=-np.cos(X)*np.sin(Y)*np.cos(Z); w=np.zeros_like(u)
        uh=np.array([np.fft.fftn(c) for c in (u,v,w)])*mask; kv=np.array([kx,ky,kz]); nu=1/Re
        def rhs(uh):
            ur=np.array([np.fft.ifftn(c).real for c in uh])
            # rotational form: u x omega
            om=np.array([np.fft.ifftn(1j*(kv[(i+1)%3]*uh[(i+2)%3]-kv[(i+2)%3]*uh[(i+1)%3])).real for i in range(3)])
            nl=np.array([ur[(i+1)%3]*om[(i+2)%3]-ur[(i+2)%3]*om[(i+1)%3] for i in range(3)])
            nlh=np.array([np.fft.fftn(c) for c in nl])*mask
            nlh=nlh-kv*(np.sum(kv*nlh,axis=0)/k2i)
            return nlh-nu*k2*uh
        def diag(uh):
            K=0.5*np.sum(np.abs(uh)**2)/N**6
            eps=nu*np.sum(k2*np.abs(uh)**2)/N**6   # = 2 nu * (1/2) sum k^2|u|^2 => epsilon = nu <omega^2>
            return K,eps
        out=[];t=0.;nst=int(round(tend/dt))
        for n in range(nst+1):
            if n%25==0: out.append((t,)+diag(uh))
            k1_=rhs(uh);k2_=rhs(uh+0.5*dt*k1_);k3_=rhs(uh+0.5*dt*k2_);k4_=rhs(uh+dt*k3_)
            uh=uh+dt/6*(k1_+2*k2_+2*k3_+k4_);t+=dt
        return np.array(out)
    for N,dt in ((32,0.04),(64,0.025)):
        t0=time.time(); o=run(N,dt=dt); i=np.argmax(o[:,2]); print('N',N,'dt',dt,'K0',o[0,1],'eps0',o[0,2],'eps peak',o[i,2],'at t',o[i,0],'K(10)',o[-1,1],'cpu',time.time()-t0)
        np.save('r2h_tg_%d.npy'%N,o)
if on('hw'):
    # E^2=(A+B U^n)(Tw-Ta). Overheat: Tw-Ta0=200K, Ta drifts +1K: fraction change in (Tw-Ta) = -1/200 -> E^2 const => (A+BU^n) changes by +0.5%
    A,B,n=1.0,1.5,0.45
    for U in (2.,10.):
        g=lambda U:A+B*U**n
        dgg=0.005  # relative increase needed in g
        # uncorrected: voltage E reading computed with Ta0 but actual Ta0+1K: E^2 = g(U)*(200-1) => inferred g_inf = E^2/200 = g*(199/200)
        gi=g(U)*199/200; Ui=((gi-A)/B)**(1/n); print('U',U,'inferred U',Ui,'rel err',Ui/U-1, 'ratio B U^n/g',B*U**n/g(U))
    # temperature error for overheat ratios
    for dT in (100,200,300): print('overheat',dT,'K: 1K drift changes E^2 by',1/dT)
    # approx: dU/U = -(1/n) (BU^n/g)^-1 * dT/dTw...
    # X-wire yaw: cooling velocity U_eff^2 = U^2 (cos^2 a + k^2 sin^2 a); k=0.2
    k=0.2
    for a in (0,10,20,45): print('yaw',a,'U_eff/U',np.sqrt(np.cos(np.radians(a))**2+k**2*np.sin(np.radians(a))**2))
if on('bs'):
    rng=np.random.default_rng(7); n=5000; phi=np.exp(-1/20.)  # integral time T_I = ... AR(1) with timescale 20 samples
    x=np.zeros(n); e=rng.normal(size=n)*np.sqrt(1-phi**2)
    for i in range(1,n): x[i]=phi*x[i-1]+e[i]
    se_naive=x.std(ddof=1)/np.sqrt(n)
    TI=(1+phi)/(1-phi)/2  # integral time in samples (sum_{-inf}^{inf} rho/2... ) -> Neff=n/(2 TI)
    neff=n*(1-phi)/(1+phi); se_theory=np.sqrt(1/neff)
    def bs(block,B=2000):
        nb=n//block; m=[]
        for b in range(B):
            idx=rng.integers(0,n-block+1,nb); m.append(np.concatenate([x[i:i+block] for i in idx]).mean())
        return np.std(m)
    print('naive se',se_naive,'theory se',se_theory,'Neff',neff)
    for b in (1,10,50,200,500): print('block',b,'se',bs(b))
    # many realizations: true sd of mean
    ms=[]
    for r in range(400):
        y=np.zeros(n); ee=rng.normal(size=n)*np.sqrt(1-phi**2)
        for i in range(1,n): y[i]=phi*y[i-1]+ee[i]
        ms.append(y.mean())
    print('true sd of mean over 400 realisations',np.std(ms))
if on('sp'):  # random vs blocked split with autocorrelated nuisance
    from scipy.spatial import cKDTree
    rng=np.random.default_rng(5); n=6000
    ar=lambda tau,n:(lambda e:__import__('scipy.signal',fromlist=['lfilter']).lfilter([np.sqrt(1-np.exp(-2/tau))],[1,-np.exp(-1/tau)],e))(rng.normal(size=n))
    x=np.cumsum(rng.normal(size=(n,3)),axis=0)*0.05+ar(200,n)[:,None]   # slowly drifting 3-d state ("flow condition")
    s=ar(30,n)*1.0                                  # slow, state-independent nuisance (sensor drift)
    y=np.sin(x[:,0])+0.5*x[:,1]+s                   # target
    r2=lambda y,p:1-np.sum((y-p)**2)/np.sum((y-y.mean())**2)
    def fit(tr,te):
        d,i=cKDTree(x[tr]).query(x[te]); return r2(y[te],y[tr][i])
    perm=rng.permutation(n); tr=perm[:int(.8*n)];te=perm[int(.8*n):]
    print('random split R2 (1-NN, overfitting model)',fit(tr,te))
    c=int(.8*n); print('chronological block split R2',fit(np.arange(c),np.arange(c,n)))
    # gapped blocked k-fold: 5 folds contiguous
    sc=[]
    for f in range(5):
        te=np.arange(f*n//5,(f+1)*n//5); tr=np.setdiff1d(np.arange(n),np.arange(max(0,te[0]-100),min(n,te[-1]+100)))
        sc.append(fit(tr,te))
    print('blocked 5-fold with 100-sample gap R2 per fold',np.round(sc,3),'mean',np.mean(sc))
if on('nd'):  # nudging Lorenz-63 observing x only
    from scipy.integrate import solve_ivp
    s,r,b=10.,28.,8/3
    f=lambda t,u:[s*(u[1]-u[0]),u[0]*(r-u[2])-u[1],u[0]*u[1]-b*u[2]]
    tt=np.arange(0,40,0.005)
    tr=solve_ivp(f,(0,40),[1,1,1],t_eval=tt,rtol=1e-10,atol=1e-12,method='RK45')
    from scipy.interpolate import CubicSpline
    xs=CubicSpline(tr.t,tr.y[0])
    for mu in (0,5,20,50):
        g=lambda t,v:[s*(v[1]-v[0])+mu*(xs(t)-v[0]),v[0]*(r-v[2])-v[1],v[0]*v[1]-b*v[2]]
        sol=solve_ivp(g,(0,40),[-5,5,30],t_eval=tt[::200],rtol=1e-9,atol=1e-11,method='RK45')
        err=np.sqrt(np.sum((sol.y-tr.y[:,::200])**2,axis=0))
        print('mu',mu,'err at t=0,5,10,20,40:',[float('%.2e'%err[int(t/1.0)]) for t in (0,5,10,20,39)])
    # exact Lyapunov ~0.9
if on('fn'):  # spectral conv layer resolution invariance
    rng=np.random.default_rng(0); m=8; W=rng.normal(size=m)+1j*rng.normal(size=m)
    def layer(u): 
        uh=np.fft.rfft(u)/len(u); out=np.zeros(len(u)//2+1,complex); out[:m]=W*uh[:m]; return np.fft.irfft(out*len(u),n=len(u))
    f=lambda x:np.sin(x)+0.5*np.cos(3*x+1)+0.2*np.sin(6*x)
    errs=[]
    for N in (32,64,128,512):
        x=np.arange(N)*2*np.pi/N; y=layer(f(x)); 
        y_ref=layer(f(np.arange(512)*2*np.pi/512))
        # compare at common points
        step=512//N; errs.append(np.max(np.abs(y-y_ref[::step])))
    print('max difference between layer evaluated at N and N=512 on shared points',errs)
if on('sh'):  # schlieren
    K=2.26e-4; rho=1.2
    n=1+K*rho
    # thermal plume dT/dy: rho ~ p/(RT); drho/dT=-rho/T ; for dT/dy=500 K/m (near heater) 
    T=300.;dTdy=500.;drdy=-rho/T*dTdy; dn=K*drdy
    L=0.2
    eps=L*dn/n
    print('n-1',n-1,'drho/dy',drdy,'dn/dy',dn,'deflection (rad) over path 0.2 m',eps,'= mrad',eps*1e3)
    f=1.0 # focal length m of schlieren mirror; image shift = f*eps
    print('image displacement for f=1 m: mm',f*eps*1e3)
    # shadowgraph contrast dI/I ~ L*z*d2n/dy2 / n ; plume with delta=2cm, DeltaT=20 K
    dT=20; d=0.02; d2n=K*(-rho/T)*dT/d**2*(-1) ; 
    print('d2n/dy2 ~',K*rho/T*dT/d**2,'contrast for L=0.2,screen z=1m:',0.2*1.0*K*rho/T*dT/d**2)
