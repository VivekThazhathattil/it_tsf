"""Spectral/FV/SE/Richardson/filter/fractional-step numerics for rbf2."""
import sys, os, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.interpolate import BarycentricInterpolator as BI
from numpy.polynomial import legendre as Lg
def lob(N): # Chebyshev-Lobatto
    return np.cos(np.pi*np.arange(N+1)/N)[::-1]
def gll(N):
    c = np.zeros(N+1); c[-1] = 1; return np.r_[-1, np.sort(Lg.legroots(Lg.legder(c))), 1]
def lebesgue(x):
    xt = np.linspace(-1, 1, 4001); w = np.array([1/np.prod(x[i]-np.delete(x, i)) for i in range(len(x))]); w = w/np.abs(w).max()
    d = xt[:, None]-x[None]; d[d == 0] = 1e-300; l = (w/d)/np.sum(w/d, 1, keepdims=True); return np.abs(l).sum(1).max()
run = lambda x: 1/(1+25*x**2)
print("Lebesgue constants N=10,20,40: equi", [round(lebesgue(np.linspace(-1, 1, N+1)), 1) for N in (10, 20, 30)], " CGL", [round(lebesgue(lob(N)), 2) for N in (10, 20, 40, 80)])
xt = np.linspace(-1, 1, 3001); Nl = [4, 8, 12, 16, 20, 24, 28, 32]
Ee = [np.abs(BI(np.linspace(-1, 1, N+1), run(np.linspace(-1, 1, N+1)))(xt)-run(xt)).max() for N in Nl]
El = [np.abs(BI(lob(N), run(lob(N)))(xt)-run(xt)).max() for N in Nl]
print("Runge errors equi", ["%.2e" % e for e in Ee], " Lobatto", ["%.2e" % e for e in El])
print("spacing: equi N=16", 2/16, " CGL min spacing", np.diff(lob(16)).min(), " ratio first-to-middle", np.diff(lob(16))[0]/np.diff(lob(16))[8], " N^-2 scaling: 1-cos(pi/N) =", 1-np.cos(np.pi/16))
# spectral element: GLL elements, h and p
f = lambda x: np.exp(np.sin(3*x)); xf = np.linspace(-1, 1, 6001)
def se_err(K, N):
    edges = np.linspace(-1, 1, K+1); x = gll(N); err = 0
    for a, b in zip(edges[:-1], edges[1:]):
        xe = (a+b)/2+(b-a)/2*x; m = (xf >= a) & (xf <= b); err = max(err, np.abs(BI(xe, f(xe))(xf[m])-f(xf[m])).max())
    return err
Ks = [1, 2, 4, 8, 16, 32]; ph = {N: [se_err(K, N) for K in Ks] for N in (2, 4, 8)}
for N, v in ph.items(): print("SE h-refinement N=%d" % N, ["%.1e" % e for e in v], "rates", np.round(-np.diff(np.log2(v)), 2))
Ns = list(range(2, 21, 2)); pe = [se_err(4, N) for N in Ns]; print("SE p-refinement K=4:", ["%.1e" % e for e in pe])
fig, ax = plt.subplots(1, 3, figsize=(11.5, 3.3))
ax[0].semilogy(Nl, Ee, 'r--o', ms=3, label='equispaced'); ax[0].semilogy(Nl, El, 'k-s', ms=3, label='Chebyshev--Lobatto'); ax[0].set_xlabel('polynomial degree $N$'); ax[0].set_ylabel(r'max error, $1/(1+25x^2)$'); ax[0].set_ylim(1e-4, 1e5); ax[0].legend(fontsize=8, loc='upper left')
for N, ls in zip((2, 4, 8), fs.LS): ax[1].loglog(Ks, ph[N], ls=ls, marker='o', ms=3, label=f'$N={N}$')
ax[1].set_xlabel('number of elements $K$'); ax[1].set_ylabel('max error'); ax[1].legend(fontsize=8, loc='lower left')
ax[2].semilogy(Ns, pe, 'k-o', ms=3); ax[2].set_xlabel('degree $N$ per element ($K=4$)'); ax[2].set_ylabel('max error')
for a, t in zip(ax, 'abc'): a.text(0.04, 0.05, f'({t})', transform=a.transAxes)
fig.subplots_adjust(wspace=0.35); fs.save(fig, 'ch32_rbf2_lobatto', params=dict(Nl=Nl, Ks=Ks))
# finite volume: cell average vs point value, face reconstruction orders
u = lambda x: np.sin(x)+0.3*np.cos(2*x)
U = lambda x: -np.cos(x)+0.15*np.sin(2*x)   # antiderivative
print("FV: cell mean minus centre value vs h^2/24 u'':")
for n in (16, 32):
    h = 2*np.pi/n; xc = (np.arange(n)+0.5)*h; ub = (U(xc+h/2)-U(xc-h/2))/h; upp = -np.sin(xc)-1.2*np.cos(2*xc); print(n, np.abs(ub-u(xc)).max(), np.abs((ub-u(xc))-h**2/24*upp).max(), h**2/24*np.abs(upp).max())
def fv_err(n, order):
    h = 2*np.pi/n; xc = (np.arange(n)+0.5)*h; ub = (U(xc+h/2)-U(xc-h/2))/h; xf = np.arange(n)*h+h
    if order == 1: uf = ub
    elif order == 2: uf = (ub+np.roll(ub, -1))/2
    elif order == 4: uf = (-np.roll(ub, 1)+7*ub+7*np.roll(ub, -1)-np.roll(ub, -2))/12
    elif order == 6: uf = (np.roll(ub, 2)-8*np.roll(ub, 1)+37*ub+37*np.roll(ub, -1)-8*np.roll(ub, -2)+np.roll(ub, -3))/60
    # convection of ubar: d(ubar)/dt = -(F_{i+1/2}-F_{i-1/2})/h with F = u_face (flux of u itself, linear advection speed 1 ... derivative of u)
    d = (uf-np.roll(uf, 1))/h; ex = (u(xf)-u(xf-h))/h; ex = np.cos(xc)-0.6*np.sin(2*xc)   # exact cell average of u'
    exact_avg = (u(xc+h/2)-u(xc-h/2))/h
    return np.abs(d-exact_avg).max()
for o in (1, 2, 4, 6):
    e = [fv_err(n, o) for n in (16, 32, 64, 128)]; print("FV face rule order", o, ["%.2e" % x for x in e], "rates", np.round(-np.diff(np.log2(e)), 2))
# differentiation amplification: noise
def cheb(N):
    x = np.cos(np.pi*np.arange(N+1)/N); c = np.r_[2, np.ones(N-1), 2]*(-1)**np.arange(N+1); X = np.tile(x, (N+1, 1)).T
    dX = X-X.T; D = np.outer(c, 1/c)/(dX+np.eye(N+1)); D -= np.diag(D.sum(1)); return D, x
print("||D||_2 Chebyshev:", {N: round(np.linalg.norm(cheb(N)[0], 2), 1) for N in (8, 16, 32, 64)}, " (2N^2+1)/6 ->", {N: round((2*N*N+1)/6, 1) for N in (8, 16, 32, 64)})
def fdD(N): h = 2*np.pi/N; return (np.roll(np.eye(N), 1, 1)-np.roll(np.eye(N), -1, 1))/(2*h)
def fourD(N):
    k = np.fft.fftfreq(N, 1/N); k[N//2] = 0; return np.real(np.fft.ifft(1j*k[:, None]*np.fft.fft(np.eye(N), axis=0), axis=0))
for N in (16, 64): print(N, "FD2 ||D||", round(np.linalg.norm(fdD(N), 2), 2), "Fourier ||D||", round(np.linalg.norm(fourD(N), 2), 2), "(=N/2)")
# noise amplification experiment: derivative of sin(x)+noise delta, rms error
rng = np.random.default_rng(0); delta = 1e-6
for N in (16, 64, 256):
    x = 2*np.pi*np.arange(N)/N; nz = delta*rng.standard_normal((200, N)); print("noise gain N=%d: FD2 %.2f  Fourier %.2f (delta=1e-6; rms derivative noise / delta)" % (N, np.sqrt(((nz@fdD(N).T)**2).mean())/delta, np.sqrt(((nz@fourD(N).T)**2).mean())/delta))
Dc, xc_ = cheb(64); nz = delta*rng.standard_normal((200, 65)); print("Chebyshev N=64 rms noise gain", np.sqrt(((nz@Dc.T)**2).mean())/delta, " max-norm gain", np.abs(Dc).sum(1).max())
# Richardson: derivative and trapezoid
h = 0.1; x0 = 1.0; D1 = lambda h: (np.sin(x0+h)-np.sin(x0-h))/(2*h); ex = np.cos(x0)
print("Richardson derivative: D(h) err", D1(h)-ex, " D(h/2) err", D1(h/2)-ex, " extrapolated (4D(h/2)-D(h))/3 err", (4*D1(h/2)-D1(h))/3-ex, " ratio of leading terms", -(h**2/6)*(-np.cos(x0)))
T = lambda n: np.trapezoid(np.exp(np.linspace(0, 1, n+1)), np.linspace(0, 1, n+1)); I = np.e-1
t1, t2, t4 = T(2), T(4), T(8); r1 = (4*t2-t1)/3; r2 = (4*t4-t2)/3; r3 = (16*r2-r1)/15
print("Romberg: T", t1-I, t2-I, t4-I, " R1", r1-I, r2-I, " R2", r3-I)
# filter: damping of smooth mode by order 2p filter
for p in (1, 2, 4):
    kh = 0.3; sym = (np.sin(kh/2))**(2*p); print("filter order 2p=%d: amplification loss for kh=0.3: %.2e; kh=2.0: %.3f" % (2*p, sym, np.sin(1.0)**(2*p)))
# Shock: Gibbs overshoot of Gaussian RBF and polynomial interpolation of step
step = lambda x: np.where(x > 0.0001, 1., 0.); xs = np.linspace(-1, 1, 41); xt = np.linspace(-1, 1, 2001)
for e in (2, 5, 10, 20):
    A = np.exp(-(e*(xs[:, None]-xs[None]))**2); lam = np.linalg.lstsq(A, step(xs), rcond=1e-14)[0]; s = np.exp(-(e*(xt[:, None]-xs[None]))**2)@lam
    print("step, Gaussian eps=%d N=41: overshoot %.3f undershoot %.3f cond %.1e" % (e, s.max()-1, -s.min(), np.linalg.cond(A)))
# TG fractional step
def tg(nu, dt, T=0.5, n=32):
    x = 2*np.pi*np.arange(n)/n; X, Y = np.meshgrid(x, x, indexing='ij'); k = np.fft.fftfreq(n, 1/n); KX, KY = np.meshgrid(k, k, indexing='ij'); K2 = KX**2+KY**2; K2[0, 0] = 1
    u = np.cos(X)*np.sin(Y); v = -np.sin(X)*np.cos(Y); F = np.fft.fft2; I_ = lambda a: np.real(np.fft.ifft2(a))
    for _ in range(int(round(T/dt))):
        uh, vh = F(u), F(v); ux, uy = I_(1j*KX*uh), I_(1j*KY*uh); vx, vy = I_(1j*KX*vh), I_(1j*KY*vh)
        us = u+dt*(-(u*ux+v*uy)-0*u)+dt*nu*I_(-K2*uh); vs = v+dt*(-(u*vx+v*vy))+dt*nu*I_(-K2*vh)   # explicit conv + diff (K2[0,0]=1 only affects mean mode)
        ush, vsh = F(us), F(vs); div = 1j*KX*ush+1j*KY*vsh; phi = -div/K2*(-1) ; phi = div/(-K2)  # lap(phi)=div
        u = I_(ush-1j*KX*phi); v = I_(vsh-1j*KY*phi)
    ex = np.exp(-2*nu*T); return np.abs(u-ex*np.cos(X)*np.sin(Y)).max(), np.abs(np.fft.ifft2(1j*KX*F(u)+1j*KY*F(v))).max()
for dt in (0.02, 0.01, 0.005): print("TG fractional-step dt=%.3f nu=0.1: err, residual divergence" % dt, tg(0.1, dt))
print("explicit diffusion limit dt<=h^2/(4 nu) for h=2pi/32,nu=0.1:", (2*np.pi/32)**2/(4*0.1), " convective dt<=h/umax", (2*np.pi/32)/1.0)
# dense inverse vs solve
for n in (1000, 2000):
    A = np.random.default_rng(0).standard_normal((n, n)); A = A@A.T+n*np.eye(n); b = np.ones(n); t0 = time.time(); np.linalg.solve(A, b); t1 = time.time(); np.linalg.inv(A); t2 = time.time()
    import scipy.linalg as sl; sl.cho_solve(sl.cho_factor(A), b); t3 = time.time()
    print("n=%d solve %.3fs inv %.3fs chol+solve %.3fs" % (n, t1-t0, t2-t1, t3-t2))

for N_, e in ((41, 20), (81, 40), (161, 80)):
    xs = np.linspace(-1, 1, N_); A = np.exp(-(e*(xs[:, None]-xs[None]))**2); lam = np.linalg.solve(A, step(xs)); s_ = np.exp(-(e*(xt[:, None]-xs[None]))**2)@lam; print("step stationary N=%d eps h=%.2f overshoot %.3f" % (N_, e*2/(N_-1), s_.max()-1))
