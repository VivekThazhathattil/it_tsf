"""Symmetric Gaussian interference channel: strong-interference regions, and sum rate / GDoF vs interference level."""
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
C = lambda s: 0.5*np.log2(1+s)
fig, ax = plt.subplots(1, 3, figsize=(10.4, 3.3))
S = 10.0
cases = [(10.0, 'k', '-', '$I=S$ (boundary)'), (30.0, 'r', '--', '$I=3S$ (strong)'), (S*(1+S), 'b', '-.', '$I=S(1+S)$ (very strong)')]
for I, c, ls, lab in cases:
    r1 = np.linspace(0, C(S), 400); r2 = np.minimum(C(S), C(S+I)-r1)
    ax[0].plot(np.r_[0, r1, C(S)], np.r_[r2[0], r2, 0], color=c, ls=ls, label=lab)
    print('I', I, 'C(S)', C(S), 'C(S+I)', C(S+I), 'sym', min(C(S), C(S+I)/2))
tin = C(S/(1+3.0))   # weak example I=3: TIN rectangle
ax[0].set_xlabel('$R_1$ (bits/use)'); ax[0].set_ylabel('$R_2$ (bits/use)'); ax[0].legend(loc='lower left'); ax[0].set_xlim(0, 2); ax[0].set_ylim(0, 2)
# sum rate vs alpha at S=1000 (30 dB)
S = 1000.0; al = np.linspace(0.01, 2.5, 500); I = S**al
tin = 2*C(S/(1+I)); dec = 2*np.minimum(C(S), C(S+I)/2); orth = C(S)*np.ones_like(al)
nrm = 2*C(S)
ax[1].plot(al, tin/nrm, 'k-', label='treat as noise'); ax[1].plot(al, np.where(al >= 1, dec, 0)/nrm, 'r--', label='decode interference')
ax[1].plot(al, orth/nrm, 'b-.', label='orthogonalise (TDMA)')
ax[1].set_xlabel(r'$\alpha=\log \mathrm{INR}/\log \mathrm{SNR}$'); ax[1].set_ylabel('sum rate / $2C(\\mathrm{SNR})$'); ax[1].legend(loc='lower right', fontsize=8); ax[1].set_ylim(0, 1.05)
a = np.linspace(0, 2.5, 501)
w = np.select([a <= .5, a <= 2/3, a <= 1, a <= 2], [1-a, a, 1-a/2, a/2], 1.0)
ax[2].plot(a, w, 'k-', label='optimal (W curve)'); ax[2].plot(a, np.where(a <= 1, 1-a, np.nan), 'r--', label='treat as noise')
ax[2].plot(a, np.where(a >= 1, np.minimum(1, a/2), np.nan), 'b-.', label='decode interference'); ax[2].plot(a, np.full_like(a, .5), 'g:', label='TDMA')
ax[2].set_xlabel(r'$\alpha=\log \mathrm{INR}/\log \mathrm{SNR}$'); ax[2].set_ylabel('GDoF per user $d(\\alpha)$'); ax[2].legend(loc='lower right', fontsize=8); ax[2].set_ylim(0, 1.05)
fs.save(fig, 'ch18_ic_regions', params=dict(S_left=10, S_mid=1000))
