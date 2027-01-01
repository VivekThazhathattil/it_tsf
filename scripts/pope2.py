"""Pope model spectrum (parameters quoted from memory: C=1.5, p0=2, cL=6.78, beta=5.2, c_eta=0.40)."""
import numpy as np
def E_pope(k,eps,nu,L,C=1.5,p0=2,cL=6.78,beta=5.2,ce=0.40):
    eta=(nu**3/eps)**0.25; fL=(k*L/np.sqrt((k*L)**2+cL))**(5/3+p0); fe=np.exp(-beta*(((k*eta)**4+ce**4)**0.25-ce)); return C*eps**(2/3)*k**(-5/3)*fL*fe
