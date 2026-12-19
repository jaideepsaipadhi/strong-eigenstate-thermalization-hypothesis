import numpy as np
X=np.array([[0,1],[1,0]]);Z=np.diag([1.,-1]);I=np.eye(2)
def op(d,L):
    r=1
    for j in range(L): r=np.kron(r,d.get(j,I))
    return r
L=4
k=(I-1j*X)/np.sqrt(2);K=1
for j in range(L):K=np.kron(K,k)
zs=np.array([[1-2*((n>>(L-1-j))&1) for j in range(L)] for n in range(2**L)])
D=np.diag(np.exp(-1j*np.pi/4*sum(zs[:,j]*zs[:,(j+1)%L] for j in range(L))))
U=K@D
S=np.zeros((2**L,2**L))
for n in range(2**L):
    b=format(n,'0%db'%L);b2=b[-2:]+b[:-2];S[int(b2,2),n]=1
H=U+U.conj().T*0.37+ (S+S.T)*0.011  # generic combo to diagonalize jointly? use projector approach
P=op({0:Z,2:Z},L)
# max over joint eigvecs: pinch P over U and S^... compute Pbar
w,V=np.linalg.eig(U)
# Group by eigenvalues of U, then within each eigenspace diagonalize S then max eigenvalue of P restricted
lam=np.round(np.angle(w),6);best=0
for l in np.unique(lam):
    idx=np.where(lam==l)[0];Q,_=np.linalg.qr(V[:,idx])
    s,W=np.linalg.eig(Q.conj().T@S@Q);ss=np.round(np.angle(s),6)
    for x in np.unique(ss):
        B=Q@W[:,ss==x];B,_=np.linalg.qr(B)
        best=max(best,np.linalg.eigvalsh(B.conj().T@P@B).max())
print(best)
