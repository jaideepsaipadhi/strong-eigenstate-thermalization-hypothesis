import numpy as np,galois,scipy.linalg as sl
exec(open('phase.py').read().split("k=5;")[0])
for k in [7,8]:
    Q,F,z,U,ps,coords=build(k)
    Tm,Z=sl.schur(U,output='complex')
    reps={}
    for i in range(1,2**(2*k)):
        v=F(i); a=int(v**(Q+1))
        if a not in reps: reps[a]=v
        if len(reps)==Q-1: break
    worst=0
    for a,v in reps.items():
        P=ps(coords(v)).to_unitary_matrix(endian='little')
        d=np.abs(np.einsum('ij,ik,kj->j',Z.conj(),P,Z)); worst=max(worst,d.max())
    print(f"Q={Q}: max |<P>| = {worst:.4f}  2/sqrt(Q) = {2/np.sqrt(Q):.4f}  ratio*sqrt(Q) = {worst*np.sqrt(Q):.3f}")
