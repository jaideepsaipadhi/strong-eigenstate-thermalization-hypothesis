import numpy as np
from scipy.stats import unitary_group
from scipy.linalg import expm,null_space
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex);g=expm(-1j*np.pi/4*np.kron(Z,Z))
rng=np.random.default_rng(5)
def su2(rng):
    M=unitary_group.rvs(2,random_state=rng);return M/np.sqrt(np.linalg.det(M))
def ring_U2_residual(Me,Mo,beta,L):
    psi=np.array([1.+0j])
    for m in range(L//2):psi=np.kron(psi,beta)
    idx=np.arange(2**L);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits;d=np.exp(-1j*np.pi/4*(zs*np.roll(zs,-1,1)).sum(1))
    def U(v):
        T=(d*v).reshape([2]*L)
        for j in range(L):T=np.moveaxis(np.tensordot(Me if j%2==0 else Mo,np.moveaxis(T,j,0),axes=(1,0)),0,j)
        return T.reshape(-1)
    return np.linalg.norm(U(U(psi))-(-1j)**L*psi)
print('--- collaborator Thm 4.1: product eigenvector of g(Me x Mo)g iff |tr(Z Me)| = |tr(Z Mo)|')
for trial in range(3):
    Me=su2(rng);t=np.trace(Z@Me).imag
    # build Mo with tr(Z Mo) = +t : Mo = m0 - i(mx X + my Y + mz Z), tr(Z Mo) = -2i mz  -> same mz, random split of the rest
    mz=-t/2;rest=np.sqrt(1-mz**2);v=rng.normal(size=3);v*=rest/np.linalg.norm(v)
    Mo=v[0]*np.eye(2)-1j*(v[1]*X+v[2]*(1j*X@Z)+mz*Z)
    G=g@np.kron(Me,Mo)@g;ev=np.linalg.eigvals(G)
    out='on the hypersurface: spec(G)/i=%s'%np.round(ev/1j,3)
    for lam in (1j,-1j):
        E=null_space(G-lam*np.eye(4),rcond=1e-9)
        if E.shape[1]>=2:
            v1,v2=E[:,0],E[:,1];a=np.linalg.det(v2.reshape(2,2));bq=np.linalg.det((v1+v2).reshape(2,2))-np.linalg.det(v1.reshape(2,2))-a;cq=np.linalg.det(v1.reshape(2,2))
            tt=np.roots([a,bq,cq])[0];p=v1+tt*v2;p/=np.linalg.norm(p);beta=g.conj().T@p
            out+=' ; product eigvec Schmidt2=%.1e ; ||U^2 psi - c psi|| at L=6,8: %.1e, %.1e'%(np.linalg.svd(p.reshape(2,2),compute_uv=False)[1],ring_U2_residual(Me,Mo,beta,6),ring_U2_residual(Me,Mo,beta,8))
    print(out)
    Mo2=su2(rng);G=g@np.kron(Me,Mo2)@g;w,V=np.linalg.eig(G)
    print('   generic pair off it: min Schmidt2 over eigenvectors of G = %.3f ; min |eig -+ i| = %.3f'%(min(np.linalg.svd(V[:,k].reshape(2,2),compute_uv=False)[1] for k in range(4)),min(abs(w-1j).min(),abs(w+1j).min())))
print('--- level statistics, rainbow class (even sites Haar gate, odd sites exp(-ibX), random J), L=10, T^2-momentum sectors')
L=10;J=0.77;b=0.61;Me=su2(rng);Mo=expm(-1j*b*X);K=np.array([[1.]],complex)
for j in range(L):K=np.kron(K,Me if j%2==0 else Mo)
idx=np.arange(2**L);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits;d=np.exp(-1j*J*(zs*np.roll(zs,-1,1)).sum(1));U=K*d[None,:]
perm=np.array([int(''.join(map(str,np.roll(bb,2))),2) for bb in bits]);T2=np.zeros((2**L,2**L));T2[perm,idx]=1
w,V=np.linalg.eig(U+0.37*T2)        # joint eigenvectors (U and T^2 commute)
mom=np.einsum('ij,ij->j',V.conj(),T2@V)/np.einsum('ij,ij->j',V.conj(),V);lam=np.einsum('ij,ij->j',V.conj(),U@V)/np.einsum('ij,ij->j',V.conj(),V)
for k in range(5):
    sel=abs(mom-np.exp(2j*np.pi*k/5))<1e-6;th=np.sort(np.angle(lam[sel]));s=np.diff(th);r=np.minimum(s[1:],s[:-1])/np.maximum(s[1:],s[:-1])
    print('   momentum %d/5: %d levels, mean gap ratio <r> = %.3f'%(k,sel.sum(),r.mean()))
print('   reference values: Poisson 0.386, COE 0.531, CUE 0.600')
