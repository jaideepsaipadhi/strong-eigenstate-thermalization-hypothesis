# Paper B, Proposition 3.6: the cluster stabilizer scar at h = pi/4, checked on a ring of 8 sites.
import numpy as np
X=np.array([[0,1],[1,0]]);Z=np.diag([1.,-1])
def U(h,L):
    k=np.cos(np.pi/4)*np.eye(2)-1j*np.sin(np.pi/4)*X
    F=np.diag(np.exp(-1j*h*np.array([1,-1])))
    K=1;Fa=1
    for j in range(L): K=np.kron(K,k);Fa=np.kron(Fa,F)
    zs=np.array([[1-2*((n>>(L-1-j))&1) for j in range(L)] for n in range(2**L)])
    e=sum(zs[:,j]*zs[:,(j+1)%L] for j in range(L))
    D=np.diag(np.exp(-1j*np.pi/4*e))
    return K@D@Fa
I=np.eye(2);Y=np.array([[0,-1j],[1j,0]])
def op(d,L):
    r=1
    for j in range(L): r=np.kron(r,d.get(j%L,I))
    return r
L=8;P=np.eye(2**L)
for m in range(L//2):
    g=-op({2*m:X,(2*m+1)%L:X},L)
    K=-op({(2*m-2)%L:Z,(2*m-1)%L:Y,2*m:Z,2*m+1:Z,(2*m+2)%L:Y,(2*m+3)%L:Z},L)
    P=P@(np.eye(2**L)+g)/2@(np.eye(2**L)+K)/2
w,V=np.linalg.eigh((P+P.conj().T)/2); psi=V[:,-1]; print('rank',round(np.trace(P).real,6))
u=U(np.pi/4,L); q=u@u@psi
print('U2 overlap',abs(np.vdot(psi,q)))
print('<X0X1>',np.vdot(psi,op({0:X,1:X},L)@psi).real)
A=sum(op({j:X,(j+1)%L:X},L) for j in range(L))/L
up=u@psi
print('avgA psi',np.vdot(psi,A@psi).real,'Upsi',np.vdot(up,A@up).real)
