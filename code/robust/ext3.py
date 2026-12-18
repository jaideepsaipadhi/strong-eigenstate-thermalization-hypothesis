import numpy as np
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
D=expm(-1j*np.pi/4*np.kron(Z,Z))
def bl(x):x=x/np.linalg.norm(x);return np.round([np.vdot(x,M@x).real for M in (X,Y,Z)],4)
def fromb(n):
    n=np.array(n)/np.linalg.norm(n); w,E=np.linalg.eigh(n[0]*X+n[1]*Y+n[2]*Z); return E[:,1]
def C(x):x=x/np.linalg.norm(x);return abs(x@np.kron(Y,Y)@x)
b,h=0.3,0.37;k=expm(-1j*b*X);F=expm(-1j*h*Z);W=D@np.kron(k,k)@D
u=fromb([-.309,.12,-.943]);v=fromb([-.309,-.12,.943])
for name,y in [("W(Fv,Fu)",W@np.kron(F@v,F@u)),("W(Fu,Fv)",W@np.kron(F@u,F@v))]:
    U_,s,Vh=np.linalg.svd(y.reshape(2,2));print(name,C(y),bl(U_[:,0]),bl(Vh[0].conj()))
print("Fu",bl(F@u),"Fv",bl(F@v))
