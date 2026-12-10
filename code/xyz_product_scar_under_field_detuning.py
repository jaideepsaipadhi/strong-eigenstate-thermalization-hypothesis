import numpy as np, scipy.sparse as sp, time
def H(L,Jx,Jy,Jz,hx,hz):
    X=sp.csr_matrix([[0,1],[1,0.]]);Z=sp.csr_matrix([[1,0],[0,-1.]]);iY=sp.csr_matrix([[0,1],[-1,0.]])
    def op(d): 
        m=sp.identity(1,format='csr')
        for i in range(L): m=sp.kron(m,d.get(i,sp.identity(2)),format='csr')
        return m
    h=0;O=0
    for j in range(L):
        k=(j+1)%L
        h=h+Jx*op({j:X,k:X})-Jy*op({j:iY,k:iY})+Jz*op({j:Z,k:Z})+hx*op({j:X})+hz*op({j:Z})
    return h,op
Jx,Jy,Jz=1.3,0.5,-0.7;e=0.05
c=np.sqrt((Jy-Jz)/(Jx-Jz));th=np.arccos(c);s=np.sin(th)
hz=(e+Jx-Jy-Jz)*c; hx0=np.tan(th)*(hz-2*(Jx-Jz)*c)
X1=np.array([[0,1],[1,0.]]);Z1=np.diag([1.,-1])
for L in [8,10,12]:
    for eps in [0,0.01,0.05,0.2]:
        h,op=H(L,Jx,Jy,Jz,hx0+eps,hz)
        Xs=sp.csr_matrix(X1);Zs=sp.csr_matrix(Z1)
        O=sum(s*op({j:Xs})+c*op({j:Zs}) for j in range(L))/L
        w,v=np.linalg.eigh(h.toarray())
        o=np.einsum('ij,ij->j',v,O@v)
        m=np.abs(w-L*e)<0.1*L
        o2=np.sort(o[m])
        print(L,eps,"n=%d max %.3f second %.3f median %.3f"%(m.sum(),o2[-1],o2[-2],np.median(o2)))
