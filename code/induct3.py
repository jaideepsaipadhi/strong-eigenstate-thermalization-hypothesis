import numpy as np, sys
from generation import layer, hop, dw, pi_op
from gen_top import down, closure
from induct2 import flip
def c1_op(L,k):   # M_{k-1} -> M_k : sum_j sigma^-_j (Z_{j-1}+Z_{j+1}), z=+1 up(not in subset), -1 down
    S0,_=layer(L,k-1); S1,idx=layer(L,k); C=np.zeros((len(S1),len(S0)))
    for a,s in enumerate(S0):
        ss=set(s)
        for j in range(L):
            if j in ss: continue
            w=(-1 if (j-1)%L in ss else 1)+(-1 if (j+1)%L in ss else 1)
            if w: C[idx[tuple(sorted(ss|{j}))],a]+=w
    return C
def solve(L,k):
    H,Dw=hop(L,k),dw(L,k)
    gen=np.hstack([pi_op(L,k),c1_op(L,k)])
    Wp=closure(gen,[H,Dw])
    u,s,vh=np.linalg.svd(down(L,k)); S=vh[(s>1e-9).sum():].T; d=S.shape[1]; n=S.shape[0]
    K=np.kron(S,S); rows=[]
    for A in (H,Dw): rows.append((np.kron(A,np.eye(n))-np.kron(np.eye(n),A.T))@K)
    rows.append(np.kron(np.eye(n),Wp.T)@K)
    for Bd in (pi_op(L,k).T, c1_op(L,k).T): rows.append(np.kron(Bd,np.eye(n))@K)
    M=np.vstack(rows); sv=np.linalg.svd(M,compute_uv=False)
    return d*d-(sv>1e-9*sv[0]).sum(), Wp.shape[1], n
if __name__=='__main__':
  for L in [int(a) for a in sys.argv[1:]]:
      res=[]
      for k in range(3,L//2+1):
          f,g,n=solve(L,k); res.append(f"k={k}: free(w)={f} (generated {g}/{n})")
      print(f"L={L}: "+"  ".join(res),flush=True)
