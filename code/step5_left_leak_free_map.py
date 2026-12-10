# Left-leak analysis of the map G_free(B) = T^{-1}[ Y_1 Z_0 delta(M^dag B M) ]  on operators over sites [1,m]  (no right cap).
# S_k = { B : ||G^j B|| = ||B||, j<=k } = number of unit singular values of G^k.
import numpy as np,itertools,sys
from scipy.linalg import expm
PX=np.array([[0,1],[1,0]],complex);PY=np.array([[0,-1j],[1j,0]]);PZ=np.diag([1.,-1]).astype(complex);PI=np.eye(2,dtype=complex);PAU=[PI,PX,PY,PZ]
# Pauli as (x,z,phase power of i): I=(0,0) X=(1,0) Y=(1,1) with Y = i X Z, Z=(0,1)
def single(a):  # index 0..3 -> (x,z,ph) with operator = i^ph X^x Z^z
    return [(0,0,0),(1,0,0),(1,1,1),(0,1,0)][a]
def mul(A,B):   # A,B dict-free: (xs,zs,ph) tuples of lists ; X^a Z^b X^c Z^d = (-1)^{b c} X^{a+c} Z^{b+d}
    xa,za,pa=A;xb,zb,pb=B;s=sum(z*x for z,x in zip(za,xb))
    return ([a^b for a,b in zip(xa,xb)],[a^b for a,b in zip(za,zb)],(pa+pb+2*s)%4)
def embed(a,site,N):
    x,z,p=single(a);xs=[0]*N;zs=[0]*N;xs[site]=x;zs[site]=z;return (xs,zs,p)
def build(m,b,h):
    N=m+2                                  # sites 0..m+1
    def delta_single(a,j):
        if a in (1,2):
            r=embed(3,j-1,N);r=mul(r,embed(a,j,N));r=mul(r,embed(3,j+1,N));return (r[0],r[1],(r[2]+2)%4)
        return embed(a,j,N)
    strs=list(itertools.product(range(4),repeat=m));index={s:i for i,s in enumerate(strs)}
    C=np.zeros((4**m,4**m),complex)
    for col,s in enumerate(strs):
        cur=([0]*N,[0]*N,0);cur=mul(cur,embed(2,1,N));cur=mul(cur,embed(3,0,N))      # Y_1 Z_0
        for j,a in enumerate(s):
            if a:cur=mul(cur,delta_single(a,j+1))
        xs,zs,ph=cur
        if xs[0] or zs[0] or xs[1] or zs[1]:continue                                 # leak
        out=[];extra=0
        for j in range(2,N):
            x,z=xs[j],zs[j]
            if x and z:out.append(2);extra+=3                                         # X Z = -i Y  -> i^3
            elif x:out.append(1)
            elif z:out.append(3)
            else:out.append(0)
        C[index[tuple(out)],col]=1j**((ph+extra)%4)
    M=expm(-1j*b*PX)@expm(-1j*h*PZ)
    R1=np.array([[np.trace(PAU[a].conj().T@M.conj().T@PAU[c]@M)/2 for c in range(4)] for a in range(4)])
    R=np.array([[1.]],complex)
    for _ in range(m):R=np.kron(R,R1)
    return C@R
if __name__=='__main__':
    for b,h,label in ((0.6,1.1,'generic'),(1.0,0.37,'generic'),(0.6,0.0,'h=0 control')):
        for m in (3,4,5,6):
            G=build(m,b,h);Gk=np.eye(4**m,dtype=complex);dims=[]
            for k in range(1,7):
                Gk=G@Gk;sv=np.linalg.svd(Gk,compute_uv=False);dims.append(int((sv>1-1e-9).sum()))
            print('b=%.2f h=%.2f (%s) m=%d: dim S_k for k=1..6: %s   [4^m=%d]'%(b,h,label,m,dims,4**m),flush=True)
