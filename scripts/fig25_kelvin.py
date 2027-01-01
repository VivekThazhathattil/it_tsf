import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
th=np.linspace(-np.pi/2+0.02,np.pi/2-0.02,2000)
tanphi=np.abs(np.cos(th)*np.sin(th)/(1+np.sin(th)**2)); print('max angle deg',np.degrees(np.arctan(tanphi.max())), np.degrees(np.arcsin(1/3)))
fig,ax=plt.subplots(figsize=(6,3.0))
for n in range(1,9):
    P=n  # in units of 2pi U^2/g
    x=P*np.cos(th)*(1+np.sin(th)**2); y=-P*np.cos(th)**2*np.sin(th)
    ax.plot(-x,y,'b-',lw=0.7)
for s in (1,-1): ax.plot([0,-9],[0,s*9*np.tan(np.radians(19.47))],'r--',lw=1)
ax.plot(0,0,'ks',ms=4); ax.set_aspect('equal'); ax.set_xlim(-9.5,0.5); ax.set_ylim(-3.5,3.5)
ax.set_xlabel(r'$x\,g/(2\pi U^2)$ (ship moves to the right)'); ax.set_ylabel(r'$y\,g/(2\pi U^2)$')
fs.save(fig,'ch25_kelvin')
