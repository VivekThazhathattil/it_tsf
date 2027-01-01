import numpy as np, figstyle as fs, matplotlib.pyplot as plt
# Slices of the 3-source Slepian-Wolf region (X3=X1^X2^Z, p=0.1) at fixed R3, all 7 constraints
h=lambda p:-p*np.log2(p)-(1-p)*np.log2(1-p); hz=h(0.1); Hj=2+hz
fig,ax=plt.subplots(figsize=(5.2,3.6)); top=2.0
for R3,c,ls in ((hz,'k','-'),(Hj/3,'r','--'),(1.0,'b','-.')):
    lo1=max(hz,1+hz-R3)   # R1>=H(X1|X2X3), R1+R3>=H(X1X3|X2)=1+hz
    lo2=lo1               # symmetric in R1,R2
    sm=max(1+hz,Hj-R3)    # R1+R2>=H(X1X2|X3)=1+hz? no: = Hj-H(X3)=1+hz; sum rate: R1+R2>=Hj-R3
    v=[(lo1,top),(lo1,max(lo2,sm-lo1)),(max(lo1,sm-lo2),lo2),(top,lo2)]
    ax.plot([a for a,b in v],[b for a,b in v],color=c,ls=ls,label=r'$R_3=%.3f$'%R3)
    print(R3,lo1,sm)
ax.set_xlim(0.3,1.6);ax.set_ylim(0.3,1.6);ax.set_xlabel(r'$R_1$ (bit per symbol)');ax.set_ylabel(r'$R_2$ (bit per symbol)');ax.legend(fontsize=8)
fs.save(fig,'ch17_audit_sw3slices',params=dict(p=0.1,R3=[hz,Hj/3,1.0]))
