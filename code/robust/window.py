# Local window test: scar <=> for all j, reduced state of M^dag P at site j equals |p_j><p_j|.
import numpy as np, scipy.optimize as so
H=np.array([[1,2+1j,0,1],[2-1j,-1,3,1j],[0,3,2,1-1j],[1,-1j,1+1j,0]])/3
G=(np.eye(4)-1j*H)@np.linalg.inv(np.eye(4)+1j*H)
L=10; N=2**L
def bond(a,b):
    M=np.zeros((N,N),complex)
    for s in range(N):
        bits=[(s>>(L-1-k))&1 for k in range(L)]; cin=2*bits[a]+bits[b]
        for co in range(4):
            nb=bits[:]; nb[a],nb[b]=co>>1,co&1
            M[sum(nb[k]<<(L-1-k) for k in range(L)),s]+=G[co,cin]
    return M
We=np.linalg.multi_dot([bond(2*k,2*k+1) for k in range(L//2)]); Wo=np.linalg.multi_dot([bond(2*k+1,(2*k+2)%L) for k in range(L//2)])
Md=np.linalg.matrix_power(We@Wo,2).conj().T
rng=np.random.default_rng(0)
def D(x,j):
    ps=[]; 
    for k in range(L):
        v=x[4*k:4*k+2]+1j*x[4*k+2:4*k+4]; ps.append(v/np.linalg.norm(v))
    P=ps[0]
    for q in ps[1:]: P=np.kron(P,q)
    v=(Md@P).reshape([2]*L); v=np.moveaxis(v,j,0).reshape(2,-1)
    rho=v@v.conj().T
    return 1-np.real(ps[j].conj()@rho@ps[j])
for j in (0,1):
    b=min(so.minimize(D,rng.normal(size=4*L),args=(j,),method='L-BFGS-B').fun for _ in range(12))
    print("site",j,"min defect",b)
