"""verify d<uv>/dy = <w*omega_y - v*omega_z> for a random periodic divergence-free field averaged over x,z (periodic in all 3 directions)"""
import numpy as np
rng=np.random.default_rng(3);N=32;L=2*np.pi
k1=np.fft.fftfreq(N,1/N);kx,ky,kz=np.meshgrid(k1,k1,k1,indexing='ij');K=[kx,ky,kz]
env=np.exp(-(kx**2+ky**2+kz**2)/6)
A=[np.fft.fftn(rng.standard_normal((N,N,N)))*env for _ in range(3)]
def d(f,i): return np.real(np.fft.ifftn(1j*K[i]*np.fft.fftn(f)))
Ah=[np.fft.ifftn(a).real for a in A]
# u = curl A
u=[d(Ah[2],1)-d(Ah[1],2), d(Ah[0],2)-d(Ah[2],0), d(Ah[1],0)-d(Ah[0],1)]
print('div',abs(sum(d(u[i],i) for i in range(3))).max())
om=[d(u[2],1)-d(u[1],2), d(u[0],2)-d(u[2],0), d(u[1],0)-d(u[0],1)]
uv=(u[0]*u[1]).mean(axis=(0,2))  # average over x,z -> function of y
ky1=np.fft.fftfreq(N,1/N);duv=np.real(np.fft.ifft(1j*ky1*np.fft.fft(uv)))
rhs=(u[2]*om[1]-u[1]*om[2]).mean(axis=(0,2))
print(abs(duv-rhs).max(),abs(duv).max())
