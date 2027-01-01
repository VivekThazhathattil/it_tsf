"""Pseudo-spectral Taylor-Green vortex DNS (2/3 dealiased, integrating-factor RK4) on [0,2pi]^3. Used by fig13_more2_validate and fig14_more2_apriori."""
import numpy as np, sys
try:
    import scipy.fft as sf
    fft3 = lambda a: sf.rfftn(a, workers=8); ifft3 = lambda a, N: sf.irfftn(a, s=(N, N, N), workers=8)
except Exception:
    fft3 = np.fft.rfftn; ifft3 = lambda a, N: np.fft.irfftn(a, s=(N, N, N))
def run(N, Re=1600., T=10., dt=0.02, tsave=(), dtout=0.1):
    nu = 1/Re; k1 = np.fft.fftfreq(N, 1/N); kz1 = np.fft.rfftfreq(N, 1/N)
    kx, ky, kz = np.meshgrid(k1, k1, kz1, indexing='ij'); k2 = kx**2+ky**2+kz**2; k2i = np.where(k2 == 0, 1, k2)
    kmax = N//3; mask = ((np.abs(kx) <= kmax) & (np.abs(ky) <= kmax) & (np.abs(kz) <= kmax)).astype(float)
    x = np.arange(N)*2*np.pi/N; X, Y, Z = np.meshgrid(x, x, x, indexing='ij')
    u = np.sin(X)*np.cos(Y)*np.cos(Z); v = -np.cos(X)*np.sin(Y)*np.cos(Z); w = np.zeros_like(u)
    U = np.array([fft3(u), fft3(v), fft3(w)])*mask
    K = np.array([kx, ky, kz])
    def rhs(U):
        u = [ifft3(c, N) for c in U]; om = [ifft3(1j*(K[(i+1) % 3]*U[(i+2) % 3]-K[(i+2) % 3]*U[(i+1) % 3]), N) for i in range(3)]
        # u x omega
        c = np.array([fft3(u[1]*om[2]-u[2]*om[1]), fft3(u[2]*om[0]-u[0]*om[2]), fft3(u[0]*om[1]-u[1]*om[0])])*mask
        c -= K*(np.sum(K*c, axis=0)/k2i)
        return c
    wt = np.ones_like(kz1)*2; wt[0] = 1
    if N % 2 == 0: wt[-1] = 1
    def diag(U):
        e = np.sum(wt*np.abs(U)**2)/N**6/2  # kinetic energy
        ens = np.sum(wt*k2*np.abs(U)**2)/N**6   # <omega^2> (=2 * enstrophy/2): sum |k|^2 |u|^2
        return e, nu*ens, np.sqrt(max(np.sum(wt*(k2**2)*np.abs(U)**2)/N**6, 0))
    E = np.exp(-nu*k2*dt/2); E2 = E*E
    t = 0.; out = []; n = 0; nsteps = int(round(T/dt)); nout = int(round(dtout/dt)); snaps = {}; spec = {}
    def spectrum(U):
        kk = np.sqrt(k2); sh = np.rint(kk).astype(int); e = 0.5*wt*np.sum(np.abs(U)**2, axis=0)/N**6
        return np.bincount(sh.ravel(), e.ravel(), minlength=N)[:N//2+1]
    for n in range(nsteps+1):
        if n % nout == 0: out.append((t,)+diag(U))
        for ts in tsave:
            if abs(t-ts) < dt/2: snaps[ts] = np.array([ifft3(c, N) for c in U]); spec[ts] = spectrum(U)
        if n == nsteps: break
        a = dt*rhs(U); b = dt*rhs(E*(U+a/2)); c = dt*rhs(E*U+b/2); d = dt*rhs(E2*U+E*c)
        U = E2*U+(E2*a+2*E*(b+c)+d)/6; U *= mask; t += dt
    return np.array(out), snaps, spec
if __name__ == '__main__':
    N = int(sys.argv[1]); o, s, sp = run(N, tsave=(9.0,))
    np.savez('cache/tgv_N%d.npz' % N, out=o, spec=sp[9.0], **({'u': s[9.0].astype(np.float32)} if N >= 96 else {}))
    print(N, 'done', o[np.argmax(o[:, 2])])
