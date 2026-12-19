import numpy as np
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
YY=np.kron(Y,Y)
def conc(x): x=x/np.linalg.norm(x); return abs(x@YY@x)
def V(J,b,h):
    D=expm(-1j*J*np.kron(Z,Z)); FK=expm(-1j*h*Z)@expm(-1j*b*X)
    return D@np.kron(FK,FK)@D
def score(J,b,h):
    v=V(J,b,h); w,E=np.linalg.eig(v@v)
    return min(conc(E[:,i])+conc(v@E[:,i]) for i in range(4))
rng=np.random.default_rng(0)
print("selfdual",[round(score(np.pi/4,np.pi/4,h),12) for h in [0.1,0.37,1.0]])
for J,b in [(np.pi/4,0.6),(0.6,np.pi/4),(0.7,0.7),(0.5,0.9)]:
    print(J,b,[round(score(J,b,h),4) for h in [0.1,0.37,1.0]])
