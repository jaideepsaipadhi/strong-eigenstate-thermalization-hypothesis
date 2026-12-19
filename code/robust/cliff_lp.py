# Delsarte-type LP at h=pi/4: max sum(phi) s.t. phi(0)=1, phi even, supp phi in {0} u S (anticommuting differences),
# phi_hat(theta) >= 0 on a grid.   Then |omega(Z0)| <= 1/sqrt(sum phi)   for every (T,tau)-invariant state.
import numpy as np, sys
from scipy.optimize import linprog
R=int(sys.argv[1]); G=int(sys.argv[2])
K=R; off=K
p=[np.zeros(2*K+1,np.uint8) for _ in range(K+1)]; p[1][off]=1
for k in range(2,K+1): p[k]=(np.convolve(p[k-1],np.ones(3,np.uint8))[1:-1]+p[k-2])%2
# half-space representatives of S: k>0 any a, or k=0 a>0 (none: p_0=0)
S=[(k,a) for k in range(1,R+1) for a in range(-k,k+1) if p[k][off+a]]
th=np.linspace(0,2*np.pi,G,endpoint=False)
T1,T2=np.meshgrid(th,th,indexing='ij'); T1=T1.ravel(); T2=T2.ravel()
# phi_hat = 1 + 2 sum_{s in S} phi_s cos(k t1 + a t2) >= 0
Acos=np.array([2*np.cos(k*T1+a*T2) for k,a in S]).T
res=linprog(c=-2*np.ones(len(S)),A_ub=-Acos,b_ub=np.ones(len(T1)),bounds=[(None,None)]*len(S),method='highs')
tot=1-res.fun
x=res.x; fh=1+Acos@x
print(f"R={R}, |S|={len(S)}, grid {G}: sum phi = {tot:.3f}  => |omega(Z0)| <= {1/np.sqrt(tot):.4f}   (min phi_hat on grid {fh.min():.1e})",flush=True)
np.save(f"lp_R{R}.npy",np.array([(k,a,v) for (k,a),v in zip(S,x)]))
