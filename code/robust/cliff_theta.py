# Lovasz-theta certificate at h=pi/4:  omega(Z0)^2 <= 1/theta(H_B), H_B = commutation graph on a box B of the orbit {T^a tau^k Z0}.
import numpy as np, sys, cvxpy as cp
exec(open('cliff_poly.py').read().split('def anti')[0].replace('K=int(sys.argv[1])','K=4*int(sys.argv[1])'))
def anti(u,w):
    dk=abs(w[0]-u[0]); da=w[1]-u[1]
    return dk>0 and p[dk][off+da]==1
n=int(sys.argv[1]); A=int(sys.argv[2])
B=[(k,a) for k in range(n) for a in range(-A,A+1)]
m=len(B); Gv=cp.Variable((m,m),PSD=True)
zeros=[(i,j) for i in range(m) for j in range(i+1,m) if not anti(B[i],B[j])]
cons=[cp.trace(Gv)==1]+[Gv[i,j]==0 for i,j in zeros]
pr=cp.Problem(cp.Maximize(cp.sum(Gv)),cons); pr.solve(solver='SCS',eps=1e-6,max_iters=50000)
th=pr.value; print(f"box k<{n}, |a|<={A}: {m} ops, theta={th:.3f}  =>  |omega(Z0)| <= {1/np.sqrt(th):.4f}",flush=True)
