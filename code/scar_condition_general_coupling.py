import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex);ZZ=np.kron(Z,Z)
T=np.array([[1,0,0,0],[0,1,1,0],[0,0,0,1]],complex);T[1]/=np.sqrt(2)
def F(J,b,h):
    M=expm(-1j*b*X)@expm(-1j*h*Z);g=expm(-1j*J*ZZ);W=T@g@np.kron(M,M)@g@T.conj().T*np.exp(-2j*J)
    v=np.linalg.det(W-np.eye(3))*np.exp(4j*J)/(-8j);return v
hs=np.linspace(0.02,np.pi-0.02,90);bs=np.linspace(0.05,np.pi/2-0.05,60)
for J in (0.3,0.5,0.6,np.pi/4-0.05,np.pi/4,np.pi/4+0.05,1.0,1.2):
    g=np.array([[F(J,b,h) for h in hs] for b in bs]);im=abs(g.imag).max();g=g.real
    frac_pos=(g>0).mean()
    print('J=%.3f: max |Im F| %.1e ; F range [%.4f, %.4f] ; fraction of grid with F>0: %.3f'%(J,im,g.min(),g.max(),frac_pos),end='')
    if 0<frac_pos<1:
        bi=np.argmax(((g>0).any(axis=1))&((g<0).any(axis=1)));row=g[bi];k=np.argmax(np.sign(row[1:])!=np.sign(row[:-1]))
        h0=brentq(lambda h:F(J,bs[bi],h).real,hs[k],hs[k+1],xtol=1e-14);print('  root: b=%.4f h=%.6f, F=%.1e'%(bs[bi],h0,F(J,bs[bi],h0).real))
    else:print()
