import numpy as np, figstyle as fs
h=lambda p: -p*np.log2(p)-(1-p)*np.log2(1-p)
fig,ax=fs.plt.subplots(1,3,figsize=(12,3.3))
dB=np.linspace(-5,30,200); sm=10**(dB/10)
for se_dB,c,ls in [(0,'k','-'),(5,'r','--'),(10,'b','-.'),(15,'c',':')]:
    se=10**(se_dB/10); ax[0].plot(dB,np.maximum(np.log2(1+sm)-np.log2(1+se),0),color=c,ls=ls,label='eavesdropper %d dB'%se_dB)
ax[0].set_xlabel('legitimate SNR (dB)'); ax[0].set_ylabel(r'secrecy capacity $C_s$ (bit/use)'); ax[0].legend()
# Gaussian wiretap region
Sm,Se=10.,3.; Cm=np.log2(1+Sm); Cs=Cm-np.log2(1+Se)
R=np.linspace(0,Cm,100); ax[1].fill_between(R,0,np.minimum(R,Cs),color='0.85'); ax[1].plot(R,np.minimum(R,Cs),'r-')
ax[1].plot([0,Cm],[0,Cm],'k:',lw=0.8); ax[1].set_xlabel(r'rate to legitimate receiver $R$ (bit/use)'); ax[1].set_ylabel(r'equivocation rate $R_e$ (bit/use)')
ax[1].text(0.2,0.75*Cs,'achievable',fontsize=9)
# BSC degraded wiretap
d1,d2=0.05,0.15; q=np.linspace(0.0005,0.9995,4000)  # main BSC(d1); eve is main cascaded with BSC with total crossover d_e=0.2
de=d1*(1-0.15)+(1-d1)*0.15
Rr=1-h(d1) if False else None
# Input Bernoulli(p): I(X;Y)=h(p*(1-2d1)+d1)-h(d1); I(X;Z)=h(p*(1-2de)+de)-h(de)
p=np.linspace(0.0005,0.5,2000); IY=h(p*(1-2*d1)+d1)-h(d1); IZ=h(p*(1-2*de)+de)-h(de)
print('de',de,'Cm',1-h(d1),'Cs',np.max(IY-IZ)); 
Rg=np.linspace(0,1-h(d1),300); Re=[]
for r in Rg:
    m=IY>=r-1e-12; Re.append(max(np.min([r,1]),0)*0+np.max(np.minimum(r,(IY-IZ)[m])) if m.any() else 0)
# uniform input maximises both; region = Re<=min(R,Cs)
ax[2].fill_between(Rg,0,Re,color='0.85'); ax[2].plot(Rg,Re,'b-'); ax[2].plot([0,Rg[-1]],[0,Rg[-1]],'k:',lw=0.8)
ax[2].set_xlabel(r'rate $R$ (bit/use)'); ax[2].set_ylabel(r'equivocation rate $R_e$ (bit/use)')
fs.save(fig,'ch19_wiretap',params=dict(Sm=Sm,Se=Se,d1=d1,de=de))
print(Cm,Cs, np.log2(1+Sm),np.log2(1+Se))
