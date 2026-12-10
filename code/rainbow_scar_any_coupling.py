# Rainbow eigenstate of U = (prod M_j) exp(-i J sum Z_j Z_{j+1}) for ANY J, ring L = 0 mod 4.
# even sites: arbitrary gate M_e ; odd sites: exp(-i b X).  Centre c (odd): |x>_c ; pairs (c-k,c+k): singlet (k odd -> even sites), |00>-|11> (k even -> odd sites); antipode: |x'>.
import numpy as np
from scipy.stats import unitary_group
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex)
rng=np.random.default_rng(3)
for L in (8,12,16,20):
    J=rng.uniform(0.2,1.3);b=rng.uniform(0.2,1.3);Me=unitary_group.rvs(2,random_state=rng);Me/=np.sqrt(np.linalg.det(Me));Mo=expm(-1j*b*X)
    c=1;n=L//2;T=None;axes=[]
    plus=np.array([1,1])/np.sqrt(2);minus=np.array([1,-1])/np.sqrt(2)
    facs=[(plus,[c]),(minus,[(c+n)%L])]
    for k in range(1,n):
        pair=(np.array([0,1,-1,0]) if k%2==1 else np.array([1,0,0,-1]))/np.sqrt(2)
        facs.append((pair.reshape(2,2),[(c-k)%L,(c+k)%L]))
    psi=np.array([1.+0j]);order=[]
    for t,sites in facs:psi=np.kron(psi,t.reshape(-1));order+=sites
    psi=np.transpose(psi.reshape([2]*L),np.argsort(order)).reshape(-1)
    idx=np.arange(2**L);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
    d=np.exp(-1j*J*(zs*np.roll(zs,-1,1)).sum(1))
    v=(d*psi).reshape([2]*L)
    for j in range(L):v=np.moveaxis(np.tensordot(Me if j%2==0 else Mo,np.moveaxis(v,j,0),axes=(1,0)),0,j)
    v=v.reshape(-1);lam=np.vdot(psi,v)
    x1=np.real(np.vdot(psi,np.moveaxis(np.tensordot(X,np.moveaxis(psi.reshape([2]*L),c,0),axes=(1,0)),0,c).reshape(-1)))
    print('L=%d J=%.3f b=%.3f random even-site gate: ||U psi - lam psi|| = %.1e, lam=%.3f%+.3fi, <X_centre> = %.3f'%(L,J,b,np.linalg.norm(v-lam*psi),lam.real,lam.imag,x1))
