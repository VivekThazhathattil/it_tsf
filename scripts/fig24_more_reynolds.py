from figstyle import *
# (label, U [m/s], L [m], nu [m2/s])
nu_a,nu_w=1.5e-5,1.0e-6
cases=[('E. coli swimming',3e-5,2e-6,nu_w),('sperm cell',1e-4,5e-5,nu_w),('sand grain settling in water',0.05,5e-4,nu_w),('blood in aorta (peak)',0.5,0.025,3.3e-6),
('water in a garden hose',2,0.015,nu_w),('golf ball, driven (air)',70,0.043,nu_a),('cyclist (air)',12,0.5,nu_a),('car, 100 km/h (air)',28,4,nu_a),('airliner wing chord, cruise (air, 11 km)',250,5,3.5e-5),('ship hull, 15 knots (water)',7.7,200,nu_w),('atmospheric front (air)',10,1e5,nu_a)]
Re=np.array([U*L/n for _,U,L,n in cases]); print(dict(zip([c[0] for c in cases],Re)))
fig,ax=plt.subplots(figsize=(6.2,3.6)); y=np.arange(len(cases))
ax.barh(y,np.log10(Re),color='0.8',edgecolor='k'); ax.set_yticks(y); ax.set_yticklabels([c[0] for c in cases],fontsize=8)
ax.set_xlabel(r'$\log_{10}\mathrm{Re}$, $\mathrm{Re}=UL/\nu$')
for v,c,lab in [(0,'r','Stokes flow (no inertia)'),(3.3,'b','pipe transition'),]: ax.axvline(v if lab[0]=='S' else np.log10(2300),color=c,ls='--' if c=='r' else ':')
ax.text(0.1,len(cases)-0.4,r'$\mathrm{Re}=1$',color='r',fontsize=8); ax.text(np.log10(2300)+0.1,-0.9,r'$\mathrm{Re}\approx2300$',color='b',fontsize=8)
ax.set_xlim(-6,12); ax.set_ylim(-1.2,len(cases)); fig.tight_layout()
save(fig,'ch24_more_reynolds',params={c[0]:dict(U=c[1],L=c[2],nu=c[3],Re=float(r)) for c,r in zip(cases,Re)})
