# find vectors that are simultaneous eigenvectors of U0 and Ztot  => eigenvectors of U_h for all h
import numpy as np, scipy.linalg as sla, sys
from commutant import ring_ops
for L in [int(a) for a in sys.argv[1:]]:
    U0,Zt,T=ring_ops(L); N=2**L; zd=np.real(np.diag(Zt)).astype(int)
    found=[]
    for m in sorted(set(zd)):
        S=np.where(zd==m)[0]; out=np.where(zd!=m)[0]
        Ms=U0[np.ix_(out,S)]                       # leakage out of sector m
        if len(out):
            u,s,vh=np.linalg.svd(Ms,full_matrices=True)
            r=(s>1e-9).sum(); K=vh[r:].conj().T      # vectors in S with no leakage
        else: K=np.eye(len(S))
        if K.shape[1]==0: continue
        A=K.conj().T@U0[np.ix_(S,S)]@K             # U0 restricted (unitary on invariant piece)
        w,v=np.linalg.eig(A)
        for j in range(len(w)):
            psi=np.zeros(N,complex); psi[S]=K@v[:,j]; psi/=np.linalg.norm(psi)
            found.append((m,w[j],psi))
    print(f"L={L}: {len(found)} h-independent eigenstates; magnetizations {[f[0] for f in found]}",flush=True)
    for m,lam,psi in found:
        z=1-2*((np.arange(N)[:,None]>>(L-1-np.arange(L)))&1)
        p=np.abs(psi)**2
        zz=np.mean([(p*(z[:,j]*z[:,(j+1)%L])).sum() for j in range(L)])
        zj=np.mean([(p*z[:,j]).sum() for j in range(L)])
        Smid=None
        M=psi.reshape(2**(L//2),-1); sv=np.linalg.svd(M,compute_uv=False)**2; sv=sv[sv>1e-14]; Smid=-(sv*np.log(sv)).sum()
        print(f"   m={m:+d} angle(lam)={np.angle(lam):+.3f}  <Z_j>={zj:+.3f} <Z_jZ_j+1>={zz:+.3f}   S_half={Smid:.3f} (Page~{(L/2)*np.log(2)-0.5:.3f})")
