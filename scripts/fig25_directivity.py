import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
th=np.linspace(0,2*np.pi,400)
fig=plt.figure(figsize=(8.5,2.8))
for i,(f,n) in enumerate([(np.ones_like(th),'monopole'),(np.abs(np.cos(th)),'dipole'),(np.abs(np.sin(2*th)),'lateral quadrupole')]):
    a=fig.add_subplot(1,3,i+1,projection='polar'); a.plot(th,f**2,'k-'); a.set_yticks([0.5,1]); a.set_yticklabels(['0.5','1']); a.set_title('')
    a.set_xlabel(n+r' ($|p|^2$, normalised)',fontsize=9)
fs.save(fig,'ch25_directivity')
