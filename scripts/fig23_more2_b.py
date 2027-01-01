import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt
kB=1.380649e-23;L2=np.log(2);T=293.0;nu=1.0e-6
D=0.05;U=2.0;Re=U*D/nu;lam=0.316*Re**-0.25
eps=lam*U**3/(2*D)   # mean dissipation per unit mass in pipe, W/kg
sdot=eps/T;bits_th=sdot/(kB*L2)
eta=(nu**3/eps)**0.25;tau=(nu/eps)**0.5;V=1e-3;Ncells=V/eta**3
ks_bits=Ncells/tau/L2*np.log(1)  # placeholder
# KS ~ N_cells * (lambda_per_cell) ~ Ncells/tau_eta (nats/s) * O(1) -> bits/s
ks=Ncells/tau/L2
probe=20e3*12
land=eps/(kB*T*L2)
print('Re',Re,'lam',lam,'eps',eps,'W/kg','sdot',sdot,'bits/s/kg',bits_th,'eta',eta,'tau',tau,'Ncells (1L)',Ncells,'KS bits/s',ks,'probe',probe,'ratio',bits_th/ks,'Landauer erasures/s',land)
vals=[probe,ks,bits_th]
lab=['one hot-wire probe\n(20 kHz, 12 bit)','Kolmogorov--Sinai-type\nrate of the 1 L of flow','thermodynamic entropy\nproduction of the 1 L']
fig,ax=plt.subplots(figsize=(5.4,3.0))
ax.barh(range(3),np.log10(vals),color=['0.85','0.6','0.3'],edgecolor='k')
ax.set_yticks(range(3));ax.set_yticklabels(lab,fontsize=8);ax.set_xlabel('$\\log_{10}$ of rate (bit/s)')
for i,v in enumerate(vals): ax.text(np.log10(v)+0.3,i,f'{v:.1e}',va='center',fontsize=8)
ax.set_xlim(0,25)
fig.tight_layout()
fs.save(fig,'ch23_more2_entprod',params=dict(D=D,U=U,T=T,nu=nu))
