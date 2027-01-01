import numpy as np, figstyle as fs, matplotlib.pyplot as plt
lg=lambda x:np.log2(x)
# (a) quadratic Gaussian two-terminal region (Wagner-Tavildar-Viswanath), unit variances
rho,D1,D2=0.9,0.1,0.1
beta=1+np.sqrt(1+4*rho**2*D1*D2/(1-rho**2)**2)
Rsum=0.5*lg((1-rho**2)*beta/(2*D1*D2)); print('Rsum',Rsum,'beta',beta)
def lb(Ro,D): return np.maximum(0.5*lg((1-rho**2+rho**2*2.0**(-2*Ro))/D),0)
g=np.linspace(0,3,901); A,B=np.meshgrid(g,g)
M=(A>=lb(B,D1))&(B>=lb(A,D2))&(A+B>=Rsum)
fig,ax=plt.subplots(figsize=(4.8,4.2))
ax.contourf(A,B,M.astype(float),levels=[0.5,1.5],colors=['0.88'])
ax.contour(A,B,M.astype(float),levels=[0.5],colors=['k'],linewidths=1.2)
ax.plot([],[],'k-',label='boundary of rate region')
ax.plot([0,Rsum],[Rsum,0],'b:',label=r'$R_1+R_2=R_{\rm sum}=2.25$')
print('corner R1',np.min(A[M]),'R2',np.min(B[M]))
ax.set_xlim(0,3);ax.set_ylim(0,3)
# corner points

ax.plot(Rsum/2,Rsum/2,'ro',ms=4,label='symmetric point')
ax.axhline(lb(100,D2),color='c',ls='-.',lw=0.8,label=r'$R_2\to\frac{1}{2}\log_2\frac{1-\rho^2}{D_2}=0.46$')
ax.set_xlabel(r'$R_1$ (bits per sample)');ax.set_ylabel(r'$R_2$ (bits per sample)');ax.legend(fontsize=7.5,loc='upper right')
fs.save(fig,'ch17_qg_region',params=dict(rho=rho,D1=D1,D2=D2))
# separate coding (D each at rate 1/2 log 1/D) and conditional
print('indep',0.5*lg(1/D1),'sum indep',lg(1/D1),'cond',0.5*lg((1-rho**2)/D1))
# (b) CEO
sx2=1.;sn2=1.
fig,ax=plt.subplots(figsize=(4.8,3.6))
sz2=np.logspace(-4,4,2000)
for L,ls,c in [(1,'-','k'),(2,'--','r'),(4,'-.','b'),(16,':','c')]:
    Dd=1/(1/sx2+L/(sn2+sz2)); R=0.5*lg(sx2/Dd)+L/2*lg(1+sn2/sz2)
    ax.plot(Dd,R,ls=ls,color=c,label=r'$L=%d$ agents'%L)
Dd=np.linspace(0.02,0.99,300); Rinf=0.5*lg(sx2/Dd)+sn2/(2*np.log(2))*(1/Dd-1/sx2)
ax.plot(Dd,Rinf,'m-',lw=0.8,label=r'$L\to\infty$')
ax.set_xlim(0.1,1);ax.set_ylim(0,8);ax.set_xlabel(r'distortion $D$ ($\sigma_X^2=\sigma_N^2=1$)');ax.set_ylabel('sum rate (bits per sample)');ax.legend(fontsize=8)
fs.save(fig,'ch17_ceo_sumrate',params=dict(sx2=sx2,sn2=sn2))
for L in (1,2,4,16):
    Dt=0.5; # find sz2 for D=0.5
    # D=1/(1+L/(1+sz2)) =0.5 -> L/(1+sz2)=1 -> sz2=L-1
    if L>1:
        s=L-1.; R=0.5*lg(1/Dt)+L/2*lg(1+1/s); print('L',L,'R(D=.5)',R)
    else: print('L',1,'D=.5 -> sz2=0, R=inf? ')
print('Rinf at .5',0.5*lg(1/.5)+1/(2*np.log(2))*(1/.5-1))
# (c) Ozarow
R=1.0; D=np.linspace(0.2501,0.6,400)
Pi=(1-D)**2; De=D**2-2.0**(-4*R); D0=2.0**(-4*R)/(1-(np.sqrt(Pi)-np.sqrt(De))**2)
fig,ax=plt.subplots(figsize=(4.8,3.4))
ax.plot(D,D0,'k-',label='Ozarow bound on $D_0$')
ax.axhline(2.0**(-4*R),color='r',ls='--',label=r'$D_0=2^{-4}=0.0625$ (single 2-bit description)')
ax.axvline(0.25,color='b',ls='-.',label=r'$D_1=D_2=2^{-2}=0.25$ (limit)')
ax.set_xlabel(r'side distortion $D_1=D_2$');ax.set_ylabel(r'central distortion $D_0$');ax.legend(fontsize=7.5);ax.set_ylim(0,0.16)
fs.save(fig,'ch17_md_ozarow',params=dict(R1=R,R2=R))
print('D0 at .25',D0[0],'at .3',np.interp(0.3,D,D0),'at .5',np.interp(0.5,D,D0))
