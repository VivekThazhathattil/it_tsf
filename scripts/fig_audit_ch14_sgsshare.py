import matplotlib; matplotlib.use('Agg')
import numpy as np, matplotlib.pyplot as plt, datetime
plt.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm'})
r=np.linspace(0.05,1,200);kap=0.41
fig,ax=plt.subplots(figsize=(4.6,3.2))
for cs,c,ls in [(0.17,'k','-'),(0.10,'r','--')]: ax.plot(r,100*(cs*r/kap)**2,c+ls,label=f'$C_s={cs}$')
ax.axhspan(10,20,color='0.9',zorder=0);ax.text(0.40,18,'10-20% band',fontsize=8)
ax.set_xlim(0.05,1);ax.set_ylim(0,18+3);ax.set_xticks([0.05,0.25,0.5,0.75,1]);ax.set_xticklabels(['0.05','0.25','0.5','0.75','1']);ax.set_yticks([0,5,10,15,20])
ax.set_xlabel('$\\Delta/y$');ax.set_ylabel('SGS share of $u_\\tau^2$ (%)');ax.legend(frameon=False,loc='center left',bbox_to_anchor=(0,0.4))
fig.tight_layout()
fig.savefig('figures/ch14_sgsshare.pdf',metadata={'Title':'ch14 SGS share of total shear stress in the log layer','Subject':'script: scripts/fig_audit_ch14_sgsshare.py; created '+datetime.datetime.now().isoformat()+'; params: kappa=0.41, Cs=0.17,0.10','Creator':'matplotlib'})
