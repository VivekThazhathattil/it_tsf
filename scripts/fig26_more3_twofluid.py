import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
H=10e-3;h=5e-3;m1,m2=1e-3,0.1;G=50.  # fluid 1 water below, fluid 2 oil above; dp/dx=-G
# u_i=-G/(2m_i) y^2 + A_i y + B_i ; u1(0)=0 -> B1=0 ; u2(H)=0
# unknowns A1,A2,B2: continuity of u at h, of shear m du/dy at h, and u2(H)=0
M=np.array([[h,-h,-1],[m1,-m2,0],[0,H,1]]);
rhs=np.array([G/(2*m1)*h**2-G/(2*m2)*h**2, m1*(G/m1*h)-m2*(G/m2*h) , G/(2*m2)*H**2])
A1,A2,B2=np.linalg.solve(M,rhs)
u1=lambda y:-G/(2*m1)*y**2+A1*y;u2=lambda y:-G/(2*m2)*y**2+A2*y+B2
y1=np.linspace(0,h,200);y2=np.linspace(h,H,200)
print('A1,A2,B2',A1,A2,B2,'u_int',u1(h),u2(h),'shear',m1*(-G/m1*h+A1),m2*(-G/m2*h+A2))
q1=np.trapezoid(u1(y1),y1);q2=np.trapezoid(u2(y2),y2);print('q1',q1,'q2',q2,'tot',q1+q2)
# single-fluid references
qw=G*H**3/(12*m1);qo=G*H**3/(12*m2);print('q water alone',qw,'oil alone',qo)
print('umax1',u1(y1).max(),'at',y1[np.argmax(u1(y1))],'umax2',u2(y2).max(),y2[np.argmax(u2(y2))])
tw=m1*A1;tt=m2*(-G/m2*H+A2);print('wall tau bottom',tw,'top',tt,'balance',tw-tt,'GH',G*H)
fig,ax=plt.subplots(figsize=(4.6,3.3))
ax.plot(u1(y1)*1e3,y1*1e3,'b-',label='water (lower)');ax.plot(u2(y2)*1e3,y2*1e3,'r--',label='oil (upper)');ax.axhline(5,c='gray',ls=':')
ax.set_xlabel(r'$u$ (mm/s)');ax.set_ylabel(r'$y$ (mm)');ax.legend()
fig.tight_layout()
fs.save(fig,'ch26_more3_twofluid',params=dict(H=H,m1=m1,m2=m2,G=G))
