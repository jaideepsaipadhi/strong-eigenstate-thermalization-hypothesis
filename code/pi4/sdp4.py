import sys, numpy as np, warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,'.')
from inv_sdp import run
X=np.array([[0,1],[1,0]]); Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1.,-1]); P={'X':X,'Y':Y,'Z':Z}
h=float(sys.argv[1])
print(f"n=4 h={h:.4f}", ' '.join(f"{s}={run(4,h,np.kron(P[s[0]],P[s[1]])):.3f}" for s in sys.argv[2:]),flush=True)
