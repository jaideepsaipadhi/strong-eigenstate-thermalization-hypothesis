import numpy as np, scipy.linalg as sla
from mt_norm import kron, I, X, Y, Z
L=10
def op(d):
    d={k%L:v for k,v in d.items()}; return kron([d.get(i,I) for i in range(L)])
N2=2**L; idx=np.arange(N2); bits=(idx[:,None]>>(L-1-np.arange(L)))&1; z=1-2*bits
Eis=np.pi/4*(z*np.roll(z,-1,axis=1)).sum(1)          # periodic ZZ
U0=kron([np.cos(np.pi/4)*I-1j*np.sin(np.pi/4)*X]*L)@np.diag(np.exp(-1j*Eis))
QR=sum(op({j:Y,j+1:Z}) for j in range(L))
print("||[U0,QR]|| =", np.abs(U0@QR-QR@U0).max())
Ztot=sum(op({j:Z}) for j in range(L))
Bs={'Z0':op({0:Z}),'X0':op({0:X}),'R0':op({0:Y,1:Z}),'X0Z1':op({0:X,1:Z})}
for beta in (0.0,0.3,1.0):
    rho=sla.expm(-beta*QR); rho/=np.trace(rho)
    K=np.zeros_like(U0); A=Ztot.astype(complex)
    out={b:[] for b in Bs}
    for Nn in range(1,L//2+1):
        K=K+A; A=U0@A@U0.conj().T          # next term alpha0^{-m}(Ztot)
        for b,B in Bs.items():
            out[b].append(np.real(np.trace(rho@(1j*(K@B-B@K)))))
    print(f"beta={beta}: "+"  ".join(f"{b}:{[round(v,3) for v in vals]}" for b,vals in out.items()))
