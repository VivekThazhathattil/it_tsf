"""Convolution / filter numerics for comp2 (ch14) and assorted numbers for the molecular, heat-transfer and anisotropy answers."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
rng = np.random.default_rng(0); N = 256; x = 2*np.pi*np.arange(N)/N; k = np.fft.fftfreq(N, 1/N)
def cconv(g, f): return np.real(np.fft.ifft(np.fft.fft(g)*np.fft.fft(f)))   # circular convolution (sum over grid, no 1/N)
# 1900: moving average of width 3 grid points
f = np.sin(2*x)+0.5*np.sin(40*x); g = np.zeros(N); g[[0, 1, -1]] = 1/3
direct = np.array([(f[(j-1) % N]+f[j]+f[(j+1) % N])/3 for j in range(N)])
print("1900 moving average vs weighted-sum formula: max diff", np.abs(cconv(g, f)-direct).max(), " gain k=2:", (1+2*np.cos(2*2*np.pi/N))/3, " gain k=40:", (1+2*np.cos(2*np.pi*40/N))/3)
# 1902 commutativity/linearity
a, b = rng.standard_normal(N), rng.standard_normal(N); G = np.exp(-(np.minimum(np.arange(N), N-np.arange(N))*2*np.pi/N)**2/(2*0.1**2)); G /= G.sum()
print("1902 |G*f-f*G| max:", np.abs(cconv(G, a)-cconv(a, G)).max(), " linearity |G*(2a+3b)-2G*a-3G*b|:", np.abs(cconv(G, 2*a+3*b)-2*cconv(G, a)-3*cconv(G, b)).max())
# 1903 convolution theorem both ways
fh = np.fft.fft(a); gh = np.fft.fft(b)
print("1903 spectral product vs physical conv:", np.abs(np.fft.fft(cconv(a, b))-fh*gh).max()/np.abs(fh*gh).max(),
      " physical product vs spectral conv/N:", np.abs(np.fft.fft(a*b)-np.real(np.fft.ifft(np.fft.fft(fh)*np.fft.fft(gh)))*0 - np.fft.ifft(np.fft.fft(fh)*np.fft.fft(gh))/N).max() if False else "see below")
conv_spec = np.array([sum(fh[q]*gh[(p-q) % N] for q in range(N)) for p in range(N)])/N
print("   FFT(a*b) vs (1/N) sum fh[q] gh[p-q]: rel diff", np.abs(np.fft.fft(a*b)-conv_spec).max()/np.abs(conv_spec).max())
# 1904 spectral content
f1 = np.sin(3*x); Gs = np.exp(-(np.minimum(np.arange(N), N-np.arange(N))*2*np.pi/N)**2/(2*0.3**2)); Gs /= Gs.sum()
cnt = lambda s: int(np.sum(np.abs(np.fft.fft(s))/N > 1e-12))
print("1904 modes in sin(3x):", cnt(f1), " after Gaussian conv:", cnt(cconv(Gs, f1)), " after multiplying by a window (x in [1,4]):", cnt(f1*((x > 1) & (x < 4))), " by sin(5x) (physical product):", cnt(f1*np.sin(5*x)))
win = f1*((x > 1) & (x < 4)); sp = np.abs(np.fft.fft(win))/N; print("   window leakage: energy outside k=3: ", 1-(sp[3]**2+sp[-3]**2)/np.sum(sp**2))
# 1907 impulse
d = np.zeros(N); d[0] = 1; print("1907 |FFT(delta)| min,max:", np.abs(np.fft.fft(d)).min(), np.abs(np.fft.fft(d)).max())
K = 8; dirich = sum(np.cos(q*x) for q in range(1, K+1))*2/N+1/N; print("   band-limited impulse (K=8) peak at x=0:", dirich[0]*N, "(=2K+1=17)")
# 1908
g_ = 9.81; 
for lam in [1.0, 0.1]: print(f"1908 gravity wave lambda={lam} m: omega={np.sqrt(g_*2*np.pi/lam):.2f} rad/s;  eddy time (eps=1 m2/s3) tau={ (1.0)**(-1/3)*(2*np.pi/lam)**(-2/3):.4f} s")
# 1909 high pass
D = 1.0; Gk = lambda kk: np.exp(-kk**2*D**2/24)
for kk in [1, 3, 6, 12, 30]: print(f"1909 Delta=1: k={kk}: low-pass gain {Gk(kk):.4f}, high-pass gain {1-Gk(kk):.4f}")
# figure
kk = np.linspace(0, 20, 400); fig, ax = plt.subplots()
ax.plot(kk, Gk(kk), 'k-', label=r'Gaussian $\hat G(k)$ (low-pass)'); ax.plot(kk, 1-Gk(kk), 'r--', label=r'$1-\hat G(k)$ (high-pass)')
ax.plot(kk, np.abs(np.sinc(kk*D/(2*np.pi))), 'b-.', label=r'moving average (box), $|\sin(k\Delta/2)/(k\Delta/2)|$')
ax.set_xlabel(r'wavenumber $k$ in units of $1/\Delta$'); ax.set_ylabel('filter gain'); ax.set_ylim(-0.05, 1.8); ax.legend(loc='upper center')
fs.save(fig, 'ch14_comp_filters', params=dict(Delta=1))
# anisotropy / info numbers
rho = -0.45; print("MI(u,v) rho=-0.45:", -0.5*np.log2(1-rho**2), "bit")
R = np.diag([1.0, 0.3, 0.5]); R[0, 1] = R[1, 0] = -0.3*0.5**0+(-0.25); 
R = np.array([[1.0, -0.25, 0], [-0.25, 0.3, 0], [0, 0, 0.5]]); kk_ = np.trace(R)/2; s2 = np.trace(R)/3
print("R eig:", np.linalg.eigvalsh(R), " D(N(0,R)||N(0,s2 I)) =", 0.5*np.log2(s2**3/np.linalg.det(R)), "bit; rho_uv=", R[0, 1]/np.sqrt(R[0, 0]*R[1, 1]), " MI uv bit=", -0.5*np.log2(1-(R[0, 1]**2/(R[0, 0]*R[1, 1]))))
b = R/np.trace(R)-np.eye(3)/3; print("b_ij=", np.round(b, 3), " II=", np.sum(b*b), " III=", np.trace(b@b@b), " Lumley sqrt-ish; eta^2=", np.sum(b*b)/6)
# molecular numbers
kB = 1.380649e-23; T = 293.0; m = 28.0134*1.66054e-27; print("v_rms N2 293K:", np.sqrt(3*kB*T/m), " mean speed:", np.sqrt(8*kB*T/(np.pi*m)))
dd = 3.7e-10; p = 101325.0; lam = kB*T/(np.sqrt(2)*np.pi*dd**2*p); print("mean free path:", lam, " collision freq:", np.sqrt(8*kB*T/(np.pi*m))/lam, " D=lam*cbar/3:", lam*np.sqrt(8*kB*T/(np.pi*m))/3)
hbar = 1.054571817e-34; h = 6.62607015e-34; c = 2.99792458e10
print("zero-point of 3D box L=1 cm N2:", 3*hbar**2*np.pi**2/(2*m*0.01**2), " kT:", kB*T, " vib zero-point (2359 cm^-1):", 0.5*h*c*2359, " J =", 0.5*h*c*2359/1.602176634e-19, "eV; vib quantum/kT:", h*c*2359/(kB*T))
# thermal
al = 2.2e-5; nu = 1.5e-5; Dc = 0.02; U = 10; Re = U*Dc/nu; f_s = 0.2*U/Dc; print("cyl Re=", Re, " f=", f_s, " penetration depth sqrt(alpha/(pi f))=", np.sqrt(al/(np.pi*f_s)), " D/sqrt(Re)=", Dc/np.sqrt(Re))
for Rex in [1e6]:
    print("turb BL: ddelta/dx=", 0.37*0.8*Rex**-0.2, "; d(delta*)/dx (delta*=delta/8)=", 0.37*0.8*Rex**-0.2/8)
print("diffusion: L=1 cm, D=1e-9:", 1e-4/1e-9, "s =", 1e-4/1e-9/3600, "h; 1 mm:", 1e-6/1e-9, "s; air D=2e-5, 1 cm:", 1e-4/2e-5, "s")
print("U^2/(2cp) air U=100:", 100**2/(2*1005), "K")
print("Cmu check kappa^2 = sig_eps sqrt(Cmu)(Ce2-Ce1):", 1.3*np.sqrt(0.09)*(1.92-1.44), " kappa from that:", np.sqrt(1.3*np.sqrt(0.09)*(1.92-1.44)), " decay exponent n=1/(Ce2-1)=", 1/(1.92-1), " alpha=Ce1-1:", 0.44, " beta=(Ce2-1)*0.09=", 0.92*0.09)
print("nu_t Smag: C_s=0.17, Delta=10mm, S=100:", (0.17*0.01)**2*100, "  half Delta:", (0.17*0.005)**2*100, " nu air ratio:", (0.17*0.01)**2*100/1.5e-5)
print("log layer P=u^3/(kappa y):", 0.05**3/(0.41*0.01))
print("Nu flat plate Re=1e6 Pr=0.71: lam", 0.332*1e3*0.71**(1/3)*1, " turb", 0.0296*1e6**0.8*0.71**(1/3))
print("curvature: dp across delta=5mm, R=0.1, U=20:", 1.2*20**2*0.005/0.1, " dyn p:", 0.5*1.2*400)
