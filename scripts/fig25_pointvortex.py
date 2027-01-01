import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
def rhs(z,G):
    d=z[:,None]-z[None,:]; np.fill_diagonal(d,1)
    w=G[None,:]/d; np.fill_diagonal(w,0)                    # u - i v = (1/2 pi i) sum G_j/(z-z_j)
    return np.conj(w.sum(1)/(2j*np.pi))
def rk4(z,G,T,h):
    out=[z.copy()]
    for i in range(int(T/h)):
        k1=rhs(z,G);k2=rhs(z+h/2*k1,G);k3=rhs(z+h/2*k2,G);k4=rhs(z+h*k3,G); z=z+h/6*(k1+2*k2+2*k3+k4); out.append(z.copy())
    return np.array(out)
fig,ax=plt.subplots(1,3,figsize=(10.5,3.0))
# dipole
G=np.array([1,-1.0]); z=np.array([0.5j*0+0+0.5j, 0-0.5j]); tr=rk4(z,G,10,0.01)
ax[0].plot(tr[:,0].real,tr[:,0].imag,'r-');ax[0].plot(tr[:,1].real,tr[:,1].imag,'b--'); print('pair speed',tr[1,0]-tr[0,0], 'expected', 1/(2*np.pi*1)*0.01)
ax[0].plot(tr[0].real,tr[0].imag,'ko',ms=4)
# co-rotating
G=np.array([1,1.0]); z=np.array([0.5+0j,-0.5+0j]); tr=rk4(z,G,8,0.01)
ax[1].plot(tr[:,0].real,tr[:,0].imag,'r-');ax[1].plot(tr[:,1].real,tr[:,1].imag,'b--');ax[1].plot(tr[0].real,tr[0].imag,'ko',ms=4)
print('period', 'T=pi d^2*2pi/(G*2)?', 2*np.pi/(1/(np.pi*1)))
# leapfrog
G=np.array([1,-1,1,-1.0]); z=np.array([0+0.5j,0-0.5j,-1.5+0.5j*1.0,-1.5-0.5j])   # two pairs
z=np.array([0+0.5j,0-0.5j,-1.2+0.5j,-1.2-0.5j]); G=np.array([1,-1,1,-1.0])
z=np.array([0+0.5j,0-0.5j,-1.0+0.3j,-1.0-0.3j]); G=np.array([1,-1,1,-1.0])
tr=rk4(z,G,40,0.005)
print('crossings of x-order between pair means:',np.sum(np.diff(np.sign(tr[:,0].real-tr[:,2].real))!=0))
# plot in frame moving with mean impulse centre: subtract mean x
cm=(tr.real*0+tr).mean(1) if False else tr.mean(1)
trr=tr-cm.real[:,None]
for k,c in zip(range(4),'rbrb'): ax[2].plot(trr[:,k].real,trr[:,k].imag,color=c,lw=0.5,ls='-' if k<2 else '--')
for a in ax: a.set_aspect('equal'); a.set_xlabel('$x$')
ax[0].set_ylabel('$y$')
fs.save(fig,'ch25_pointvortex',params=dict(Gamma=1))
