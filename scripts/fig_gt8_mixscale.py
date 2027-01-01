import sys,os,json;sys.path.insert(0,os.path.dirname(__file__))
import numpy as np,matplotlib.pyplot as plt,figstyle as fs
r=json.load(open(os.path.join(os.path.dirname(__file__),'gt8_mix.json')))
fig,ax=plt.subplots(figsize=(4.6,3.4))
sty={'path':'ko-','barbell':'bs--','torus2d':'r^-.','hypercube':'cv:','rr3':'m*-','complete':'g+-'}
lab={'path':'path','barbell':'two cliques + bridge','torus2d':'square torus','hypercube':'hypercube','rr3':'random 3-regular','complete':'complete graph'}
for k,v in r.items():
    n=np.array([x[0] for x in v]);t=np.array([x[1] for x in v]);ax.loglog(n,t,sty[k],ms=4,lw=1,label=lab[k])
nn=np.array([16,256.]);ax.loglog(nn,0.1*nn**2,'0.6',lw=0.8);ax.text(40,60,'$0.1\\,n^2$',fontsize=8,color='0.3',rotation=38)
ax.loglog(nn,0.25*nn,'0.6',lw=0.8);ax.text(30,3.0,'$0.25\\,n$',fontsize=8,color='0.3',rotation=18)
ax.set_xlabel('number of nodes $n$');ax.set_ylabel('mixing time $t_{\\mathrm{mix}}(1/4)$ (lazy walk)');ax.legend(fontsize=7,frameon=False,loc='upper left',ncol=2,columnspacing=1.0)
ax.set_ylim(1,4e5)
fs.save(fig,'ch35_gt_mixscale',params=dict(eps=0.25,walk='lazy simple random walk'))
