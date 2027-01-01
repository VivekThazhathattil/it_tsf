import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
def cells(ReL,dxp,dzp,r=1.05,Ndz=1.0):
    cf=0.0592*ReL**-0.2;ut=np.sqrt(cf/2);Lp=ReL*ut             # length in wall units (U=1, nu=1/ReL -> L+ = ReL*utau/U)
    dp=0.37*ReL**0.8/ReL**0*0   # placeholder
    dl=0.37*ReL**-0.2;dplus=dl*ReL*ut                           # delta+ (delta/L=0.37 Re^-0.2)
    Ny=np.log(1+dplus*(r-1))/np.log(r)
    Nxz=Lp*Lp/(dxp*dzp)                                         # square patch L x L
    return Nxz*Ny,Nxz,Ny,Lp,dplus
Re=np.logspace(5,9,50)
fig,ax=plt.subplots(figsize=(5.2,3.3))
for (n,dx,dz),c,ls in zip([('DNS',10,5),('wall-resolved LES',50,15)],'kr',['-','--']):
    N=np.array([cells(R,dx,dz)[0] for R in Re]);ax.loglog(Re,N,c=c,ls=ls,label=n)
    for R in (1e7,):
        t=cells(R,dx,dz);print(n,'Re',R,'N',t[0],'Nxz',t[1],'Ny',t[2],'L+',t[3],'delta+',t[4],'bits@8bit,4var',t[0]*4*8)
sl=np.polyfit(np.log(Re),np.log([cells(R,10,5)[0] for R in Re]),1);print('slope',sl[0])
ax.set_xlabel(r'$\mathrm{Re}_L$');ax.set_ylabel('number of grid cells $N$');ax.legend()
fig.tight_layout()
fs.save(fig,'ch26_more3_dof',params=dict(r=1.05))
