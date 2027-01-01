import numpy as np
def modes(s,tol):
    tail=np.sqrt(np.clip(1-np.cumsum(s**2)/np.sum(s**2),0,None));return int(np.argmax(tail<tol)+1)
X=np.linspace(0,1,512,endpoint=False);ts=np.linspace(0,1,200)
wrap=lambda d:(d+.5)%1-.5
for w in (0.1,0.05,0.02):
    F=np.array([np.exp(-wrap(X-.25-0.5*t)**2/(2*w**2)) for t in ts]).T;s=np.linalg.svd(F,compute_uv=False)
    G=np.array([np.exp(-wrap(X-.5)**2/(2*(w**2+0.0003*t*w**2*1000/1000+ (0.1*t)**2*w**2*0))) for t in ts]).T
    # diffusing blob: width grows from w to 1.5w
    G=np.array([np.exp(-wrap(X-.5)**2/(2*(w*(1+0.5*t))**2)) for t in ts]).T;s2=np.linalg.svd(G,compute_uv=False)
    print('w',w,'translating bump modes(1%,0.1%):',modes(s,.01),modes(s,.001),' spreading bump:',modes(s2,.01),modes(s2,.001))
