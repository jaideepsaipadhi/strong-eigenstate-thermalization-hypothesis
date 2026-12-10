# Time-independent Hamiltonian class: H = sum_j J_j Z_j Z_{j+1} + sum_j hx_j X_j + sum_{even j} (hz_j Z_j + hy_j Y_j) + g sum_{even e} Z_{e} X_{e+1} Z_{e+2}
# (no Z or Y field on odd sites), couplings mirror-symmetric about an odd site c, ring L = 0 mod 4.  Claim: the rainbow state is an exact eigenstate.
import numpy as np
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
def ap(psi,ops,L):
    v=psi.reshape([2]*L)
    for j,o in ops:v=np.moveaxis(np.tensordot(o,np.moveaxis(v,j,0),axes=(1,0)),0,j)
    return v.reshape(-1)
rng=np.random.default_rng(8)
for L in (8,12,16):
    c=1;n=L//2
    # mirror-symmetric random couplings about site c: bond (c+k,c+k+1) <-> (c-k-1,c-k); site c+k <-> c-k
    Jb={};hx={};hz={};hy={}
    for k in range(n):
        v=rng.normal();Jb[((c+k)%L,(c+k+1)%L)]=v;Jb[((c-k-1)%L,(c-k)%L)]=v
    for k in range(n+1):
        a,b2,c2=rng.normal(size=3)
        for s in ((c+k)%L,(c-k)%L):hx[s]=a;hz[s]=b2 if s%2==0 else 0.0;hy[s]=c2 if s%2==0 else 0.0
    g=rng.normal()
    plus=np.array([1,1])/np.sqrt(2);minus=np.array([1,-1])/np.sqrt(2);facs=[(plus,[c]),(minus,[(c+n)%L])]
    for k in range(1,n):
        pair=(np.array([0,1,-1,0]) if k%2==1 else np.array([1,0,0,-1]))/np.sqrt(2);facs.append((pair,[(c-k)%L,(c+k)%L]))
    psi=np.array([1.+0j]);order=[]
    for t,sites in facs:psi=np.kron(psi,t.reshape(-1));order+=sites
    psi=np.transpose(psi.reshape([2]*L),np.argsort(order)).reshape(-1)
    Hpsi=np.zeros_like(psi)
    for (a,b2),v in Jb.items():Hpsi+=v*ap(psi,[(a,Z),(b2,Z)],L)
    for s in range(L):
        Hpsi+=hx[s]*ap(psi,[(s,X)],L)
        if s%2==0:Hpsi+=hz[s]*ap(psi,[(s,Z)],L)+hy[s]*ap(psi,[(s,Y)],L)+g*ap(psi,[(s,Z),((s+1)%L,X),((s+2)%L,Z)],L)
    E=np.vdot(psi,Hpsi).real
    print('L=%d random mirror-symmetric couplings (ZZ, X everywhere, Z and Y on even sites, 3-body ZXZ): ||H psi - E psi|| = %.1e, E = %.4f, hx_c - hx_antipode = %.4f, <X_c> = %.3f'%(L,np.linalg.norm(Hpsi-E*psi),E,hx[c]-hx[(c+n)%L],np.vdot(psi,ap(psi,[(c,X)],L)).real))
