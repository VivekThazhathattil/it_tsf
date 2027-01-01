import numpy as np
def modes(s,tol):
    tail=np.sqrt(np.clip(1-np.cumsum(s**2)/np.sum(s**2),0,None));return int(np.argmax(tail<tol)+1)
n=256;Aint=np.tril(np.ones((n,n)))/n;s=np.linalg.svd(Aint,compute_uv=False);print('antiderivative modes 1%:',modes(s,.01),'0.1%',modes(s,.001))
kk=np.fft.fftfreq(n,1/n)*2*np.pi
Hh=np.real(np.fft.ifft(np.exp(-0.01*kk**2)[:,None]*np.fft.fft(np.eye(n),axis=0),axis=0));s=np.linalg.svd(Hh,compute_uv=False);print('heat modes 1%',modes(s,.01))
X=np.linspace(0,1,512,endpoint=False);ts=np.linspace(0,1,200)
for w in (0.2,0.05,0.01):
    F=np.array([np.tanh((((X-0.5*t-0.25)+.5)%1-.5)/w) for t in ts]).T
    s=np.linalg.svd(F,compute_uv=False);print('transported tanh front width',w,'modes for 1% rel error:',modes(s,.01),' 0.1%:',modes(s,.001))
# Gaussian blob diffusing (no transport)
for t in (0.002,):
    F=np.array([np.exp(-((((X-.5)+.5)%1-.5)**2)/(2*(0.02**2+2*0.005*tt*0+ 0.0001*tt)))  for tt in ts]).T
    s=np.linalg.svd(F,compute_uv=False);print('spreading blob modes 1%',modes(s,.01))
