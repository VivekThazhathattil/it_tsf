"""Phase slips (vortex dislocations) in a spanwise Ginzburg-Landau model with a spanwise frequency mismatch."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
from figstyle import plt
L, N = 60., 256; z = np.arange(N)*L/N; k = 2*np.pi*np.fft.fftfreq(N, L/N)
def run(delta, T=300., dt=0.02, c1=0.0, c2=0.0, seed=1):
    om = delta*np.cos(2*np.pi*z/L)  # local detuning of the shedding frequency along the span
    rng = np.random.default_rng(seed); A = 0.1*(rng.standard_normal(N)+1j*rng.standard_normal(N)) + 1.0
    Lk = 1 - (1+1j*c1)*k**2; E = np.exp(Lk*dt/2); out = []; ns = int(T/dt)
    def nl(A): return (-(1+1j*c2)*np.abs(A)**2 + 1j*om)*A
    for n in range(ns):  # strang splitting: linear half step (spectral), nonlinear RK2 step
        A = np.fft.ifft(E*np.fft.fft(A)); a1 = A + dt*nl(A); A = A + 0.5*dt*(nl(A)+nl(a1)); A = np.fft.ifft(E*np.fft.fft(A))
        if n % 25 == 0: out.append(A.copy())
    return np.array(out), dt*25
if __name__ == '__main__':
    fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.4)); fig.subplots_adjust(wspace=0.3)
    for a, d, lab in zip(ax, [0.05, 0.4], ['(a)', '(b)']):
        A, dtp = run(d); t = np.arange(len(A))*dtp
        sel = t > 250
        print('delta', d, 'min |A| late', np.abs(A[sel]).min(), 'mean |A|', np.abs(A[sel]).mean())
        a.imshow(A[sel].real, aspect='auto', origin='lower', extent=[0, L, t[sel][0], t[sel][-1]], cmap='RdBu_r', vmin=-1.2, vmax=1.2)
        a.set_xlabel('spanwise position $z$'); a.set_ylabel('time $t$')
    fs.save(fig, 'ch27_cy_dislocation', params=dict(L=L, N=N, deltas=[0.05, 0.4]))
