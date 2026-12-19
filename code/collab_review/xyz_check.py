import numpy as np
X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1]);I=np.eye(2)
def op(o,j,L):
    M=np.array([[1]])
    for k in range(L): M=np.kron(M,o if k==j else I)
    return M
def H(L,Jx,Jy,Jz,hx,hz):
    Hm=0
    for j in range(L):
        k=(j+1)%L
        Hm=Hm+Jx*op(X,j,L)@op(X,k,L)+Jy*op(Y,j,L)@op(Y,k,L)+Jz*op(Z,j,L)@op(Z,k,L)+hx*op(X,j,L)+hz*op(Z,j,L)
    return Hm
Jx,Jy,Jz,hz=1.3,0.4,-0.7,0.9
ct=np.sqrt((Jy-Jz)/(Jx-Jz)); th=np.arccos(ct); hx=np.tan(th)*(hz-2*(Jx-Jz)*ct)
for L in (8,10):
    Hm=H(L,Jx,Jy,Jz,hx,hz); v=np.array([np.cos(th/2),np.sin(th/2)]); P=v
    for _ in range(L-1): P=np.kron(P,v)
    E=np.vdot(P,Hm@P).real; res=np.linalg.norm(Hm@P-E*P)
    ev=np.linalg.eigvalsh(Hm); pos=(ev<E).mean(); deg=(abs(ev-E)<1e-8).sum()
    print("L",L,"residual",res,"E/L",E/L,"spectral position (fraction below)",round(pos,3),"degeneracy",deg,"hx",hx)
