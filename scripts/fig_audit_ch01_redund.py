import numpy as np,matplotlib,datetime
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm'})
m=np.arange(2,130);k=np.floor(np.log2(m));L=k+2-2**(k+1)/m;rho=L-np.log2(m)
fig,ax=plt.subplots(figsize=(6.2,3.2))
ax.plot(m,rho,'k.-',lw=0.6,ms=4,label=r'$\rho(m)=L_m-\log_2 m$')
ax.axhline(2-1/np.log(2)-np.log2(2*np.log(2)),color='r',ls='--',lw=1,label=r'$0.0861$ bit')
ax.set_xscale('log',base=2);ax.set_xticks([2,4,8,16,32,64,128]);ax.set_xticklabels(['2','4','8','16','32','64','128'])
ax.set_xlabel(r'number of equiprobable outcomes $m$');ax.set_ylabel(r'redundancy $\rho$ (bit)');ax.set_ylim(0,0.1);ax.set_yticks([0,0.05,0.0861,0.1]);ax.set_yticklabels(['0','0.05','0.0861','0.1'])
ax.legend(frameon=False,loc='lower center',bbox_to_anchor=(0.5,1.0),ncol=2);fig.tight_layout()
fig.savefig('figures/ch01_p344redund.pdf',metadata={'Title':'ch01 Huffman redundancy for m equiprobable outcomes','Subject':'script: scripts/fig_audit_ch01_redund.py; created '+datetime.datetime.now().isoformat()+'; params: m=2..129','Creator':'matplotlib'})
