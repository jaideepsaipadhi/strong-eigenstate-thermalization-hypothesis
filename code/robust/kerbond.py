import numpy as np,sys
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex)
V=expm(-1j*0.45*X)@expm(-1j*0.3*Z)@expm(-1j*0.2*X); V=V/np.sqrt(np.linalg.det(V))
L=int(sys.argv[1]);n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1;sg=1-2*bits
cz=np.ones(n)
for j in range(L): cz*=np.where(bits[:,j]&bits[:,(j+1)%L],-1,1)
K=V
for _ in range(L-1):K=np.kron(K,V)
U=K*cz[None,:]
w,E=np.linalg.eig(U)
def pauli_apply(M,p,j):  # p in 'XYZ' at site j, M n x m
    if p=='Z': return sg[:,j][:,None]*M
    f=idx^(1<<j); out=M[f]
    if p=='Y': out=out*(1j*sg[:,j])[:,None]   # Y|s> = i(-1)^s |1-s> ; (Y M)[i]= i*(-1)^{s_i'}... 
    return out
def tavg(M,p,q):
    out=0
    for j in range(L): out=out+pauli_apply(pauli_apply(M,q,(j+1)%L),p,j)
    return out/L
for sgn in (1,-1):
    Q=E[:,np.abs(w-sgn)<1e-8];Q,_=np.linalg.qr(Q)
    best=[]
    for p in 'XYZ':
        for q in 'XYZ':
            A=Q.conj().T@tavg(Q,p,q); A=(A+A.conj().T)/2
            best.append((round(abs(np.linalg.eigvalsh(A)).max(),3),p+q))
    best.sort(reverse=True); print(L,sgn,"dim",Q.shape[1],best[:4],flush=True)
