# Does the pi/4 non-tracial invariant state survive at h = pi/4 + eps? Bootstrap SDP upper bounds on <P> for 2-site Paulis.
import sys, numpy as np, warnings; warnings.filterwarnings('ignore')
sys.path.insert(0, '..'); sys.path.insert(0, '.')
from inv_sdp import run
I=np.eye(2); X=np.array([[0,1],[1,0]]); Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1.,-1])
P={'X':X,'Y':Y,'Z':Z}
n=int(sys.argv[1]); hs=[float(x) for x in sys.argv[2:]]
for h in hs:
    out=[]
    for a in 'XYZ':
        for b in 'XYZ':
            out.append((run(n,h,np.kron(P[a],P[b])),a+b))
    out.sort(reverse=True)
    print(f"n={n} h={h:.4f} top:", ' '.join(f"{s}={v:.3f}" for v,s in out[:4]),flush=True)
