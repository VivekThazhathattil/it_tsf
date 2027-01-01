"""Audit fix for ch12_more3_ratedist: the original script divided the distortion by 2 twice; here D=sum dof*0.5*min(sigma^2,theta)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
k, r, b = 'k', 'r', 'b'; LS = fs.LS
nuv, L, eps, Lb = 1.5e-5, 0.1, 1.25, 0.5; eta = (nuv**3/eps)**0.25
Ek = lambda kk: 1.5*eps**(2/3)*kk**(-5/3)*(kk*L/np.sqrt((kk*L)**2+6.78))**(11/3)*np.exp(-5.2*(((kk*eta)**4+0.4**4)**0.25-0.4))
dk = 2*np.pi/Lb; n = np.arange(1, 4001); kn = n*dk; En = Ek(kn)*dk; dof = 8*np.pi*n**2; s2 = En/(dof/2); K = En.sum()
ths = np.logspace(np.log10(s2.max()), np.log10(s2.min()), 600); bits = []; lost = []
for th in ths:
    act = s2 > th; bits.append((dof[act]*0.5*np.log2(s2[act]/th)).sum()); lost.append((dof*0.5*np.where(act, th, s2)).sum()/K)
bits = np.array(bits); lost = np.array(lost)
for ls in (0.1, 0.01, 1e-3, 1e-4):
    i = np.argmin(abs(lost-ls)); act = s2 > ths[i]; nc = np.max(np.where(act))+1
    print('lost', lost[i], 'n_c', nc, 'k_c eta', kn[nc-1]*eta, 'active dof', dof[act].sum(), 'bits', bits[i], 'bit/dof', bits[i]/dof[act].sum())
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].loglog(bits, lost, k); ax[0].set_xlabel('rate $R$ (bit per snapshot)'); ax[0].set_ylabel('energy lost $D/\\mathcal{K}$'); ax[0].set_ylim(1e-6, 1); ax[0].set_xlim(1e2, 2e9)
ax[1].loglog(kn*eta, s2, r, ls=LS[1]); ax[1].axhline(ths[np.argmin(abs(lost-1e-2))], color=b, ls=LS[2]); ax[1].set_ylim(1e-14, 1e-2)
ax[1].set_xlabel('$k\\eta$'); ax[1].set_ylabel('variance $\\sigma_n^2$ (m$^2$/s$^2$)')
fig.tight_layout(); fs.save(fig, 'ch12_ratedist_fixed', params=dict(L=L, eps=eps, nu=nuv, box=Lb, note='D=sum dof*min(s2,theta)/2'))
