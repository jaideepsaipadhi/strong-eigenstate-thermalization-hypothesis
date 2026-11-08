# Dispersion lemma test: max over histories a of ||Pi_{a_n}(n)...Pi_{a_1}(1)Pi_{a_0}(0)||, Pi_a(t)=U^-t (1+aZ_0)/2 U^t
import numpy as np, itertools, sys
from mt_norm import U_kim
L=int(sys.argv[1]) if len(sys.argv)>1 else 10
for h in [0.0,0.3]:
    U=U_kim(L,np.pi/4,np.pi/4,h); d=2**L; z=1-2*(np.arange(d)&1)
    Ut=np.eye(d,dtype=complex); Pt=[]
    for t in range(5):
        Pt.append([Ut.conj().T@np.diag((1+a*z)/2)@Ut for a in (1,-1)]); Ut=U@Ut
    for n in range(1,5):
        best=0
        for a in itertools.product((0,1),repeat=n+1):
            M=Pt[0][a[0]]
            for t in range(1,n+1): M=Pt[t][a[t]]@M
            best=max(best,np.linalg.norm(M,2))
        print(f"h={h} n={n} max norm={best:.4f} log2={np.log2(best):.3f}")
