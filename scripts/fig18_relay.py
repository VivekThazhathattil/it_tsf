"""Gaussian full-duplex relay on a line: cut-set, DF, CF, direct vs relay position and vs SNR."""
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
C = lambda s: 0.5*np.log2(1+s)
rho = np.linspace(0, 1, 2001)
def rates(Ssd, Ssr, Srd):
    mac = C(Ssd+Srd+2*rho*np.sqrt(Ssd*Srd))
    cut = np.max(np.minimum(C((1-rho**2)*(Ssr+Ssd)), mac))
    df = np.max(np.minimum(C((1-rho**2)*Ssr), mac))
    cf = C(Ssd+Ssr/(1+(1+Ssd+Ssr)/Srd))
    return C(Ssd), cut, df, cf
def line(P, d, a=3.0): return P*1.0, P*d**-a, P*(1-d)**-a
if __name__ == '__main__':
    fig, ax = plt.subplots(1, 2, figsize=(9.6, 3.4))
    d = np.linspace(0.05, 0.95, 91); R = np.array([rates(*line(10, x)) for x in d])
    for j, (lab, ls) in enumerate([('direct', '-'), ('cut-set', '--'), ('DF', '-.'), ('CF', ':')]):
        ax[0].plot(d, R[:, j], color='krbc'[j], ls=ls, label=lab)
    ax[0].set_xlabel('relay position $d$ (source at 0, destination at 1)'); ax[0].set_ylabel('rate (bits per channel use)'); ax[0].legend()
    P = np.logspace(-1, 3, 81); R2 = np.array([rates(*line(p, 0.5)) for p in P])
    for j, (lab, ls) in enumerate([('direct', '-'), ('cut-set', '--'), ('DF', '-.'), ('CF', ':')]):
        ax[1].plot(10*np.log10(P), R2[:, j], color='krbc'[j], ls=ls, label=lab)
    ax[1].set_xlabel('SNR of the direct link, $10\\log_{10}P$ (dB)'); ax[1].set_ylabel('rate (bits per channel use)'); ax[1].legend()
    fs.save(fig, 'ch18_relay_rates', params=dict(alpha=3, P_left=10, d_right=0.5))
    for x in (0.3, 0.5, 0.7): print(x, line(10, x), rates(*line(10, x)))
    print(rates(*line(100,0.5)), rates(*line(1000,0.5)))
