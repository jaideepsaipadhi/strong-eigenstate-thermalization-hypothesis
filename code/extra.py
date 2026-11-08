import numpy as np, scipy.linalg as sla
from commutant import ring_ops
from commutant_k import sector_basis, comm_null
for L,ks in ((6,[3]),(8,[0,4])):
    U0,Zt,T=ring_ops(L); N=2**L; secs=sector_basis(T,L,N)
    for k in ks:
        V=secs[k]; n=V.shape[1]; A=V.conj().T@U0@V; B=V.conj().T@Zt@V
        nul=comm_null([A,B],n)
        # random hermitian element of commutant -> eigenspaces = isotypic decomposition
        c=np.random.default_rng(0).normal(size=nul.shape[1]); E=(nul@c).reshape(n,n); E=(E+E.conj().T)/2
        w,v=sla.eigh(E); 
        groups=[]; 
        for x in w:
            if groups and abs(x-groups[-1][0])<1e-7: groups[-1][1]+=1
            else: groups.append([x,1])
        dims=[g[1] for g in groups]
        print(f"L={L} k={k}: sector dim {n}, commutant dim {nul.shape[1]}, invariant-subspace dims {dims}")
        for g,(val,m) in enumerate(groups):
            if m<=4:
                W=v[:,np.abs(w-val)<1e-7]; Wf=V@W
                mz=np.real(np.diag(Wf.conj().T@Zt@Wf)); 
                print(f"   small block dim {m}: <Ztot> on it {np.round(mz,3)}; Ztot-spread {np.round(np.real(np.diag(Wf.conj().T@Zt@Zt@Wf))-mz**2,3)}")
                for j in range(m):
                    psi=Wf[:,j]; top=np.argsort(-np.abs(psi))[:4]
                    print("      top basis states:",[(format(t,f'0{L}b'),round(abs(psi[t])**2,3)) for t in top])
