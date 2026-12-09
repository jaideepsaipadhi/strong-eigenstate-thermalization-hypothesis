import numpy as np,sys,itertools
from scipy.linalg import expm
n=int(sys.argv[1]);hs=[float(x) for x in sys.argv[2:]]
lo,hi=-2*n-2,1;S=hi-lo+1;D=2**S
I=np.eye(2);X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
def op(d):
    r=np.array([[1.]],complex)
    for j in range(lo,hi+1):r=np.kron(r,d.get(j,I))
    return r
def shiftL(A):  # T^{-1}: site j -> j-1
    t=A.reshape([2]*(2*S));perm=list(range(1,S))+[0];t=t.transpose(perm+[S+p for p in perm]);return t.reshape(D,D)
for h in hs:
    HZ=sum(np.pi/4*op({j:Z,j+1:Z}) for j in range(lo,hi))+h*sum(op({j:Z}) for j in range(lo,hi+1))
    HX=sum(np.pi/4*op({j:X}) for j in range(lo,hi+1))
    U=expm(-1j*HX)@expm(-1j*HZ);Ud=U.conj().T
    Phi=lambda A:shiftL(Ud@A@U)
    C=[op({-1:Z,0:X}),op({-1:Z,0:Y}),op({0:Z})];chir=[C]
    for k in range(1,n):chir.append([Phi(g) for g in chir[-1]])
    # group of chiral Paulis
    win=list(range(-2*n+1,1))
    w=2*n;a0=win[0]-lo;b0=hi-win[-1]
    def ext(M):
        t=M.reshape([2]*(2*S));idx=tuple([0]*a0+[slice(None)]*w+[0]*b0)*2;return t[idx].reshape(2**w,2**w)
    def emb(m):return np.kron(np.kron(np.eye(2**a0),m),np.eye(2**b0))
    chs=[[ext(g) for g in gens] for gens in chir]
    def E(A):
        for gens in chs:
            A=(A+sum(g@A@g.conj().T for g in gens))/4
        return A
    win=list(range(-2*n+1,1))
    rng=np.random.default_rng(0);basis=[]
    Ploc=[I,X,Y,Z]
    for _ in range(4**n+16):
        w=len(win);R=rng.normal(size=(2**w,2**w))+1j*rng.normal(size=(2**w,2**w))
        A=R
        basis.append(E(A))
    V=np.array([b.reshape(-1) for b in basis])
    # orthonormal basis of span
    u,sv,vh=np.linalg.svd(V,full_matrices=False);r=(sv>1e-8*sv[0]).sum()
    B=vh[:r]
    # odd under X0,Y0
    X0=op({0:X});Y0=op({0:Y})
    Bm=[emb(b.reshape(2**w,2**w)) for b in B]
    odd=[(b-X0@b@X0)/2 for b in Bm];odd=[(b-Y0@b@Y0)/2 for b in odd]
    Vo=np.array([ext(b).reshape(-1) for b in odd]);u,sv,vh=np.linalg.svd(Vo,full_matrices=False);ro=(sv>1e-8*sv[0]).sum()
    L=[emb(v.reshape(2**w,2**w)) for v in vh[:ro]];L=[l/np.sqrt(np.vdot(l,l).real) for l in L]
    L=[l.reshape(-1) for l in L]
    PL=np.array([Phi(l.reshape(D,D)).reshape(-1) for l in L]);LL=np.array(L)
    M=(LL.conj()@PL.T)
    ev=np.linalg.eigvals(M)
    print(n,h,'dimD',r,'dimL',ro,'specrad',round(max(abs(ev)),4),flush=True)
