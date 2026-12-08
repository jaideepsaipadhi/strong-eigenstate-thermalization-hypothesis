# Localization of light-cone chain factors C_n = beta^n(C_0), beta = tau^{-1} T, KIM at field h (dual-unitary)
import numpy as np, sys, itertools
h=float(sys.argv[1]); NMAX=int(sys.argv[2])
I=np.eye(2); X=np.array([[0,1],[1,0]],complex); Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1.,-1]).astype(complex)
def op(M,site,A):
    r=np.eye(1)
    for j in range(M): r=np.kron(r,A if j==site else I)
    return r
def U(M):  # open chain, Heisenberg tau(A)=U^dag A U
    d=2**M; idx=np.arange(d); b=(idx[:,None]>>(M-1-np.arange(M)))&1; z=1-2*b
    ph=np.pi/4*(z[:,:-1]*z[:,1:]).sum(1)+h*z.sum(1)
    k=(I-1j*X)/np.sqrt(2); K=np.eye(1)
    for _ in range(M): K=np.kron(K,k)
    return K@np.diag(np.exp(-1j*ph))
def shift(A,M):  # A on sites 0..M-2 (as M-site op with identity on last) -> shifted right by one
    d=2**M; A=A.reshape([2]*(2*M))
    perm=[M-1]+list(range(M-1)); A=A.transpose(perm+[p+M for p in perm])
    return A.reshape(d,d)
def beta(A,M,Um): B=shift(A,M); return Um@B@Um.conj().T
M=4
Um=U(M)
gens=[beta(op(M,s,P),M,Um) for s in (0,1) for P in (X,Z)]
# C_0 = {x on sites 0,1 : [x, gens]=0}
basis=[np.kron(np.kron(P,Q),np.eye(4)) for P in (I,X,Y,Z) for Q in (I,X,Y,Z)]
Acols=[]
for B in basis: Acols.append(np.concatenate([(B@g-g@B).ravel() for g in gens]))
Amat=np.array(Acols).T; u,s,vh=np.linalg.svd(Amat); null=vh[np.abs(np.r_[s,np.zeros(16-len(s))])<1e-9].conj()
print('dim C_0 =',len(null))
C0=[sum(c*b for c,b in zip(v,basis)) for v in null]
def profile(O,M):
    O=O/np.sqrt(np.trace(O.conj().T@O).real/2**M); w=[]
    T=O.reshape([2]*(2*M))
    for j in range(M):
        # weight on non-identity at site j = 1 - |tr_j part|^2 normalized
        tj=np.trace(T,axis1=j,axis2=j+M)/2
        w.append(1-np.sum(np.abs(tj)**2)/2**(M-1))
    return np.array(w)
# pick a traceless element of C_0 and evolve
x=[c for c in C0 if abs(np.trace(c))<1e-9][0]
for n in range(NMAX+1):
    Mn=2+2*n+2
    xn=np.kron(x[:4,:4]*0+x.reshape(4,4,4,4).trace(axis1=1,axis2=3)/4 if False else x, np.eye(1))  # placeholder
    break
# evolve properly on growing M
xloc=x.reshape(4,4,4,4)  # (s0s1, s2s3) x (s0s1,s2s3)
xs=np.einsum('aibi->ab',xloc.reshape(4,4,4,4))/4  # reduce to sites 0,1
cur=xs; curM=2
for n in range(NMAX+1):
    w=profile(np.kron(cur,np.eye(1)),curM)
    print(f'n={n} support[0,{curM}) weight profile:',' '.join(f'{v:.2f}' for v in w),flush=True)
    if n==NMAX: break
    M=curM+2; A=np.kron(cur,np.eye(4)); cur=beta(A,M,U(M)); curM=M
