import numpy as np
exec(open('phase.py').read().split("k=5;")[0])
for k in [4,5,6,7]:
    Q,F,z,U,ps,coords=build(k)
    w,V=np.linalg.eig(U); V,_=np.linalg.qr(V)
    reps={}
    for i in range(1,2**(2*k)):
        v=F(i); a=int(v**(Q+1)); reps.setdefault(a,v)
    od=0;dg=0
    for a,v in reps.items():
        P=ps(coords(v)).to_unitary_matrix(endian='little')
        M=np.abs(V.conj().T@P@V); dg=max(dg,np.diag(M).max()); np.fill_diagonal(M,0); od=max(od,M.max())
    print(f"Q={Q}: max diag*sqrtQ={dg*np.sqrt(Q):.3f}  max offdiag*sqrtQ={od*np.sqrt(Q):.3f}")
