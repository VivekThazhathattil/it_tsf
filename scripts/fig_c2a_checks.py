"""Numerical verification of every number quoted in notes/onenote/c2a.tex (no figures)."""
import numpy as np
np.set_printoptions(precision=6, linewidth=140)
print('--- A. difference operators, f=sin x at x0=1')
f, x0 = np.sin, 1.0
ex1, ex2 = np.cos(x0), -np.sin(x0)
for h in [0.2, 0.1, 0.05, 0.025]:
    fw = (f(x0+h)-f(x0))/h-ex1; bw = (f(x0)-f(x0-h))/h-ex1
    ce = (f(x0+h)-f(x0-h))/(2*h)-ex1; sd = (f(x0+h)-2*f(x0)+f(x0-h))/h**2-ex2
    print(f'h={h:6.3f} fw={fw:.4e} bw={bw:.4e} ce={ce:.4e} sd={sd:.4e}  pred fw={h/2*ex2:.4e} ce={-h*h/6*np.cos(x0)*(-1)*(-1):.4e}')
# predicted: fw err = h/2 f'' ; central = h^2/6 f''' ; second diff = h^2/12 f''''
for h in [0.1]:
    print('pred fw', h/2*(-np.sin(x0)), 'bw', -h/2*(-np.sin(x0)), 'ce', h*h/6*(-np.cos(x0)), 'sd', h*h/12*np.sin(x0))
print('--- B. compact scheme, 5x5 example, u=sin x, h=0.1, nodes x_i=i h, i=0..6, exact u0\',u6\' known')
h = 0.1; xs = h*np.arange(7); u = np.sin(xs); up = np.cos(xs)
A = np.diag(np.ones(5))+np.diag(0.25*np.ones(4), 1)+np.diag(0.25*np.ones(4), -1)
b = 3/(4*h)*(u[2:7]-u[0:5]); b[0] -= 0.25*up[0]; b[-1] -= 0.25*up[6]
print('b', b)
# Thomas
n = 5; a_ = np.full(n, .25); b_ = np.ones(n); c_ = np.full(n, .25); d = b.copy()
cp = np.zeros(n); dp = np.zeros(n)
cp[0] = c_[0]/b_[0]; dp[0] = d[0]/b_[0]
for i in range(1, n):
    m = b_[i]-a_[i]*cp[i-1]; cp[i] = c_[i]/m; dp[i] = (d[i]-a_[i]*dp[i-1])/m
    print('pivot', i, m)
x = np.zeros(n); x[-1] = dp[-1]
for i in range(n-2, -1, -1): x[i] = dp[i]-cp[i]*x[i+1]
print('cp', cp, 'dp', dp); print('sol', x, 'np', np.linalg.solve(A, b)); print('exact', up[1:6])
print('err compact', x-up[1:6]); print('err central2', (u[2:7]-u[0:5])/(2*h)-up[1:6])
print('max err ratio', abs(x-up[1:6]).max(), abs((u[2:7]-u[0:5])/(2*h)-up[1:6]).max())
print('dense LU flops N=128', 2/3*128**3, 'thomas 8N', 8*128)
print('periodic order test')
def compact_periodic(u, h):
    N = len(u); A = np.eye(N)+0.25*np.eye(N, k=1)+0.25*np.eye(N, k=-1); A[0, -1] = A[-1, 0] = 0.25
    r = 3/(4*h)*(np.roll(u, -1)-np.roll(u, 1)); return np.linalg.solve(A, r)
prev = None
for N in [16, 32, 64, 128]:
    xg = 2*np.pi*np.arange(N)/N; hh = 2*np.pi/N
    e4 = abs(compact_periodic(np.exp(np.sin(xg)), hh)-np.cos(xg)*np.exp(np.sin(xg))).max()
    e2 = abs((np.roll(np.exp(np.sin(xg)), -1)-np.roll(np.exp(np.sin(xg)), 1))/(2*hh)-np.cos(xg)*np.exp(np.sin(xg))).max()
    k = np.fft.fftfreq(N, 1/N); es = abs(np.fft.ifft(1j*k*np.fft.fft(np.exp(np.sin(xg)))).real-np.cos(xg)*np.exp(np.sin(xg))).max()
    # explicit 4th order
    g = np.exp(np.sin(xg)); d4 = (8*(np.roll(g, -1)-np.roll(g, 1))-(np.roll(g, -2)-np.roll(g, 2)))/(12*hh)
    e4x = abs(d4-np.cos(xg)*g).max()
    print(N, f'compact {e4:.3e} central2 {e2:.3e} explicit4 {e4x:.3e} spectral {es:.3e}', '' if prev is None else f'orders c {np.log2(prev[0]/e4):.2f} c2 {np.log2(prev[1]/e2):.2f} e4 {np.log2(prev[2]/e4x):.2f}')
    prev = (e4, e2, e4x)
print('--- C. Burgers Godunov / LF one-cell example, lambda=0.8')
fl = lambda u: u*u/2
lam = 0.8
def Fgod(a, b):
    if a <= b:
        if a >= 0: return fl(a)
        if b <= 0: return fl(b)
        return 0.0
    s = (a+b)/2; return fl(a) if s > 0 else fl(b)
def Flf(a, b): return 0.5*(fl(a)+fl(b))-(1/(2*lam))*(b-a)
uu = np.array([1., 1, 0, 0])
for nm, F in [('god', Fgod), ('lf', Flf)]:
    Fi = [F(uu[i], uu[i+1]) for i in range(3)]; print(nm, 'fluxes', Fi, 'new u1,u2', uu[1]-lam*(Fi[1]-Fi[0]), uu[2]-lam*(Fi[2]-Fi[1]))
print('transonic ul=-1 ur=1: god', Fgod(-1, 1), 'naive 0.5(fl+fr)', 0.5*(fl(-1)+fl(1)), 'LF', Flf(-1, 1))
print('--- D. LF amplification, nu=0.8')
nu = 0.8
for th in [np.pi/2, np.pi/4, np.pi/8]:
    Glf = np.cos(th)-1j*nu*np.sin(th); Gf = 1-1j*nu*np.sin(th)
    print(f'theta={th:.4f} |G_LF|={abs(Glf):.4f} |G_FTCS|={abs(Gf):.4f}  10 steps LF {abs(Glf)**10:.4f} FTCS {abs(Gf)**10:.3f}')
print('LF visc coefficient/ (dx^2/dt) ', (1-nu**2)/2, ' at nu=0.2 ', (1-0.04)/2, ' ratio nuLF/(a dx/2) nu=.8 :', (1-nu**2)/nu, ' nu=0.2:', (1-0.04)/0.2, 'upwind (1-nu)', 1-nu, 1-0.2)
print('--- E. rotation invariance of Navier-Stokes residual (sympy)')
import sympy as sp
x, y, z, t, nu, rho = sp.symbols('x y z t nu rho')
X = sp.Matrix([x, y, z])
# arbitrary smooth fields (not a solution): residual is what must transform as a vector
u = sp.Matrix([sp.sin(y+t)*z+x**2, sp.cos(x*z)+y*t, sp.exp(-x)*y+z**3])
p = sp.sin(x)*y+z*t**2
def resid(u, p, X):
    r = []
    for i in range(3):
        adv = sum(u[j]*sp.diff(u[i], X[j]) for j in range(3))
        r.append(sp.diff(u[i], t)+adv+sp.diff(p, X[i])/rho-nu*sum(sp.diff(u[i], X[j], 2) for j in range(3)))
    return sp.Matrix(r)
ang = sp.Rational(1, 3)
Q = sp.Matrix([[sp.cos(ang), -sp.sin(ang), 0], [sp.sin(ang), sp.cos(ang), 0], [0, 0, 1]])
# improper: add reflection
for name, QQ in [('rotation', Q), ('reflection', Q*sp.diag(1, 1, -1))]:
    xp = sp.Matrix(sp.symbols('xp yp zp'))  # primed coordinates
    xo = QQ.T*xp
    sub = {x: xo[0], y: xo[1], z: xo[2]}
    up = QQ*u.subs(sub, simultaneous=True); pp = p.subs(sub, simultaneous=True)
    Rp = resid(up, pp, xp)
    R = resid(u, p, X)
    pt = {xp[0]: 0.3, xp[1]: -0.7, xp[2]: 0.5, t: 0.4, nu: 0.01, rho: 1.2}
    Rp_n = np.array(Rp.subs(pt).evalf(), dtype=float).ravel()
    xo_n = xo.subs(pt)
    R_n = np.array((QQ*R.subs({x: xo_n[0], y: xo_n[1], z: xo_n[2], t: 0.4, nu: 0.01, rho: 1.2})).evalf(), dtype=float).ravel()
    print(name, 'R\' at point', Rp_n, ' Q R at point', R_n, ' max diff', abs(Rp_n-R_n).max())
print('--- F. DFT example N=4 and N=64')
fn = np.array([1, 2, 0, -1.]); print('DFT N=4', np.fft.fft(fn), 'inverse', np.fft.ifft(np.fft.fft(fn)).real)
N = 64; xg = 2*np.pi*np.arange(N)/N; g = np.sin(3*xg)+0.5*np.cos(10*xg); G = np.fft.fft(g)
print('N=64 nonzero m:', [(m, np.round(G[m], 6)) for m in range(N) if abs(G[m]) > 1e-9])
g2 = np.sin(40*xg); G2 = np.fft.fft(g2); print('alias sin40x:', [(m, np.round(G2[m], 6)) for m in range(N) if abs(G2[m]) > 1e-9])
print('N^2, N log2 N for N=1024:', 1024**2, 1024*10)
print('--- G. solenoidal projection energy fraction (random field)')
rng = np.random.default_rng(1)
Nn = 16; k1 = np.fft.fftfreq(Nn, 1/Nn); KX, KY, KZ = np.meshgrid(k1, k1, k1, indexing='ij'); K2 = KX**2+KY**2+KZ**2; K2[0, 0, 0] = 1
uh = [np.fft.fftn(rng.standard_normal((Nn,)*3)) for _ in range(3)]
kd = KX*uh[0]+KY*uh[1]+KZ*uh[2]
ph = [uh[0]-KX*kd/K2, uh[1]-KY*kd/K2, uh[2]-KZ*kd/K2]
e0 = sum((abs(a)**2).sum() for a in uh); e1 = sum((abs(a)**2).sum() for a in ph)
print('retained fraction', e1/e0, ' div after', abs(KX*ph[0]+KY*ph[1]+KZ*ph[2]).max())
kk = np.array([1., 1, 0]); Gv = np.array([1., 0, 0]); print('PG for k=(1,1,0),G=(1,0,0):', Gv-kk*(kk@Gv)/(kk@kk))
print('--- H. spectral derivative vs FD for exp(sin x) (done above). Non-smooth |sin x| errors')
for N in [16, 64, 256]:
    xg = 2*np.pi*np.arange(N)/N; g = abs(np.sin(xg)); dex = np.sign(np.sin(xg))*np.cos(xg)
    k = np.fft.fftfreq(N, 1/N); d = np.fft.ifft(1j*k*np.fft.fft(g)).real
    k2 = abs(d-dex); print(N, 'spectral max err (|sin x|)', k2.max(), 'rms', np.sqrt((k2**2).mean()))
print('--- I. triad count, box |k_i|<=2, k=(1,0,0)')
import itertools
modes = list(itertools.product(range(-2, 3), repeat=3)); S = set(modes)
kv = (1, 0, 0); cnt = sum(1 for pm in modes if tuple(kv[i]-pm[i] for i in range(3)) in S); print('ordered pairs', cnt)
print('modes', len(modes))
cnt0 = 0
for kv in modes:
    cnt0 += sum(1 for pm in modes if tuple(kv[i]-pm[i] for i in range(3)) in S)
print('total triads (ordered p,q) over all k in box', cnt0, ' vs (modes)^2', len(modes)**2)
print('--- J. Parseval, 1D example and random 3D')
N = 64; xg = 2*np.pi*np.arange(N)/N; g = np.sin(3*xg)+0.5*np.cos(10*xg); gh = np.fft.fft(g)/N
print('mean sq/2', 0.5*np.mean(g**2), 'sum 0.5|gh|^2', 0.5*np.sum(abs(gh)**2), 'E(3)', 0.5*(abs(gh[3])**2+abs(gh[-3])**2), 'E(10)', 0.5*(abs(gh[10])**2+abs(gh[-10])**2))
Nn = 32; k1 = np.fft.fftfreq(Nn, 1/Nn); KX, KY, KZ = np.meshgrid(k1, k1, k1, indexing='ij'); Kmag = np.sqrt(KX**2+KY**2+KZ**2); K2 = Kmag**2; K2[0, 0, 0] = 1
uh = [np.fft.fftn(rng.standard_normal((Nn,)*3)) for _ in range(3)]
env = Kmag**2*np.exp(-Kmag**2/16)
uh = [a*env for a in uh]
kd = KX*uh[0]+KY*uh[1]+KZ*uh[2]; uh = [uh[0]-KX*kd/K2, uh[1]-KY*kd/K2, uh[2]-KZ*kd/K2]
us = [np.fft.ifftn(a).real for a in uh]  # real? the product of random*env symmetric not guaranteed -> take real part then re-FFT
uh = [np.fft.fftn(a) for a in us]
Ephys = 0.5*np.mean(sum(a**2 for a in us)); uhn = [a/Nn**3 for a in uh]
Espec = 0.5*sum((abs(a)**2).sum() for a in uhn); print('KE phys', Ephys, 'spec', Espec)
shell = np.rint(Kmag).astype(int); Ek = np.array([0.5*sum((abs(a)**2)[shell == s].sum() for a in uhn) for s in range(shell.max()+1)]); print('sum shells', Ek.sum())
gradsq = sum(np.mean((np.fft.ifftn(1j*kq*a).real)**2) for a in uh for kq in (KX, KY, KZ))
eps_over_nu_spec = 2*np.sum(Kmag**2*0.5*sum(abs(a)**2 for a in uhn)); print('<|grad u|^2> phys', gradsq, ' 2*sum k^2 E', eps_over_nu_spec)
print('--- K. triad detailed balance with random solenoidal vectors')
def rsol(kv):
    v = rng.standard_normal(3)+1j*rng.standard_normal(3); return v-kv*(kv@v)/(kv@kv)
kv = np.array([1., 2, -1]); pv = np.array([-3., 1, 2]); qv = -kv-pv
A, B, C = (rsol(kv).conj(), rsol(pv).conj(), rsol(qv).conj())  # A=u*(k), etc.
Tk = np.imag((kv@B)*(C@A)+(kv@C)*(A@B)); Tp = np.imag((pv@C)*(A@B)+(pv@A)*(B@C)); Tq = np.imag((qv@A)*(B@C)+(qv@B)*(C@A))
print('Tk Tp Tq', Tk, Tp, Tq, 'sum', Tk+Tp+Tq)
print('--- L. extras')
th = np.linspace(1e-4, np.pi, 400001)
c4 = (4/3*np.sin(th)-np.sin(2*th)/6); cp = 1.5*np.sin(th)/(1+0.5*np.cos(th)); c2 = np.sin(th)
for nm, kt in [('central2', c2), ('central4', c4), ('compact4', cp)]:
    for tol in [0.01]:
        bad = np.where(abs(kt/th-1) > tol)[0][0]; print(nm, 'theta_max', th[bad], 'PPW', 2*np.pi/th[bad])
print('k~/k at theta=pi/2: central2', 1/(np.pi/2), 'second diff ratio', 4*np.sin(np.pi/4)**2/(np.pi/2)**2)
print('(8/3)... ppw ratios', (8.3/5.6)**3, (8.3/5.6)**4)
f = np.sin; x0 = 1; h = 0.1
print('one-sided 2nd order fw err', (-3*f(x0)+4*f(x0+h)-f(x0+2*h))/(2*h)-np.cos(x0), 'pred -h^2/3 f\'\'\'', -h*h/3*(-np.cos(x0)))
print('f=x^4 second diff at 1, h=0.1', (1.1**4-2+0.9**4)/0.01)
print('upwind nu_num c=2,h=5e-3', 2*0.005/2)
print('Burgers-like: ratio LF/upwind visc', (1+0.8)/0.8, (1+0.2)/0.2)
print('--- M. convolution identity, 3D band-limited |k_i|<=2, N=16')
Nn = 16; Kb = 2; kk1 = np.fft.fftfreq(Nn, 1/Nn)
KX, KY, KZ = np.meshgrid(kk1, kk1, kk1, indexing='ij'); band = (abs(KX) <= Kb) & (abs(KY) <= Kb) & (abs(KZ) <= Kb)
Kv = [KX, KY, KZ]
uhat = []
for i in range(3):
    a = rng.standard_normal((Nn,)*3)+1j*rng.standard_normal((Nn,)*3); uhat.append(a*band)
# make real: u real field -> symmetrize via ifft real part
ur = [np.fft.ifftn(a).real for a in uhat]; uhat = [np.fft.fftn(a)*band for a in ur]
uh = [a/Nn**3 for a in uhat]   # Fourier coefficients u = sum uh e^{ikx}
ur = [np.fft.ifftn(a*Nn**3).real for a in uh]
G_phys = []
for i in range(3):
    dui = [np.fft.ifftn(1j*Kv[j]*uh[i]*Nn**3).real for j in range(3)]
    G_phys.append(np.fft.fftn(sum(ur[j]*dui[j] for j in range(3)))/Nn**3)
modes = [(a, b, c) for a in range(-Kb, Kb+1) for b in range(-Kb, Kb+1) for c in range(-Kb, Kb+1)]
def U(i, m): return uh[i][m[0] % Nn, m[1] % Nn, m[2] % Nn]
worst = 0; ref = 0
for kmode in [(1, 0, 0), (2, 1, -1), (0, 0, 0), (3, 2, 1), (4, 0, 0), (-3, 1, 4)]:
    for i in range(3):
        s = 0
        for pm in modes:
            qm = tuple(kmode[d]-pm[d] for d in range(3))
            if max(abs(v) for v in qm) > Kb: continue
            s += sum(1j*qm[j]*U(j, pm) for j in range(3))*U(i, qm)
        gp = G_phys[i][kmode[0] % Nn, kmode[1] % Nn, kmode[2] % Nn]; worst = max(worst, abs(s-gp)); ref = max(ref, abs(gp))
print('max |convolution - FFT of product|', worst, 'scale', ref)
print('--- N. NS Galerkin: sum of T over modes, projection identity')
Nn = 16; Kb = 3; kk1 = np.fft.fftfreq(Nn, 1/Nn); KX, KY, KZ = np.meshgrid(kk1, kk1, kk1, indexing='ij'); Kv = [KX, KY, KZ]
band = (abs(KX) <= Kb) & (abs(KY) <= Kb) & (abs(KZ) <= Kb); K2 = KX**2+KY**2+KZ**2; K2s = K2.copy(); K2s[0, 0, 0] = 1
uh = [(rng.standard_normal((Nn,)*3)+1j*rng.standard_normal((Nn,)*3))*band for _ in range(3)]
uh = [np.fft.fftn(np.fft.ifftn(a).real)*band for a in uh]
kd = sum(Kv[i]*uh[i] for i in range(3)); uh = [uh[i]-Kv[i]*kd/K2s for i in range(3)]; uh = [a*band for a in uh]
uh = [np.fft.fftn(np.fft.ifftn(a).real)*band for a in uh]  # enforce reality (projection commutes with conj symmetry)
print('div max', abs(sum(Kv[i]*uh[i] for i in range(3))).max())
ur = [np.fft.ifftn(a).real for a in uh]
Gh = [np.fft.fftn(sum(ur[j]*np.fft.ifftn(1j*Kv[j]*uh[i]).real for j in range(3)))*band for i in range(3)]
Tm = -np.real(sum(np.conj(uh[i])*Gh[i] for i in range(3)))/Nn**6
PG = [Gh[i]-Kv[i]*sum(Kv[j]*Gh[j] for j in range(3))/K2s for i in range(3)]
Tp = -np.real(sum(np.conj(uh[i])*PG[i] for i in range(3)))/Nn**6
print('sum T', Tm.sum(), 'sum|T|', abs(Tm).sum(), ' max |T - T_proj|', abs(Tm-Tp).max())
