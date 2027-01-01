from figstyle import *
g=1.4; M=np.linspace(0,1,200)
r_isen=((1+(g-1)/2*M**2)**(g/(g-1))-1)/(0.5*g*M**2+1e-30)   # (p0-p)/(0.5 rho U^2)
r_isen[0]=1
M2=np.linspace(0,1,200); ser=1+M2**2/4+(2-g)/24*M2**4
print('Ma=0.3',((1+0.2*0.09)**3.5-1)/(0.7*0.09),'Ma=0.5',((1+0.2*0.25)**3.5-1)/(0.7*0.25),'Ma=1 ratio',r_isen[-1])
fig,ax=plt.subplots(1,2,figsize=(6.6,2.8))
ax[0].plot(M,r_isen,'k',label='exact isentropic'); ax[0].plot(M2,1+M2**2/4,'r--',label=r'$1+\mathrm{Ma}^2/4$'); ax[0].plot(M2,ser,'b:',label=r'$+\,(2-\gamma)\mathrm{Ma}^4/24$')
ax[0].axhline(1,color='0.6',lw=0.6); ax[0].set_xlabel(r'$\mathrm{Ma}=U/a$'); ax[0].set_ylabel(r'$(p_0-p)/(\frac{1}{2}\rho U^2)$'); ax[0].legend(fontsize=8,loc='upper left')
U=np.linspace(5,300,200); a=340.3; err=(np.sqrt(2*(((1+0.2*(U/a)**2)**3.5-1)*101325)/1.225)/U-1)*100
ax[1].plot(U,err,'k'); ax[1].set_xlabel(r'true speed $U$ (m/s)'); ax[1].set_ylabel('speed error (%)')
fig.tight_layout(); save(fig,'ch24_more_pitot',params=dict(gamma=g,a=a))
print('err at 100,200,300',[(np.sqrt(2*(((1+0.2*(u/a)**2)**3.5-1)*101325)/1.225)/u-1)*100 for u in (100,200,300)])
