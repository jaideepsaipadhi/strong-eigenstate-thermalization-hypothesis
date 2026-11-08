# induction step: w in End(S_top) such that  Wfull = Stop w Stop^T  satisfies
#   [Wfull,Hop]=[Wfull,DW]=0 and Wfull vanishes on closure(Pi M_{k-2})   -> want dim = 0
import numpy as np, sys
from generation import hop, dw, pi_op
from gen_top import down, closure
if __name__=='__main__':
  for L in [int(a) for a in sys.argv[1:]]:
      out=[]
      for k in range(3,L//2+1):
          H,Dw=hop(L,k),dw(L,k); Wp=closure(pi_op(L,k),[H,Dw])
          u,s,vh=np.linalg.svd(down(L,k)); S=vh[(s>1e-9).sum():].T; d=S.shape[1]; n=S.shape[0]
          rows=[]
          # vec(S w S^T) = (S ⊗ S) vec(w) with row-major ravel: vec(A w B)=kron(A,B^T)vec(w)
          K=np.kron(S,S)                       # maps vec(w) (d*d) -> vec(Wfull) (n*n)
          for A in (H,Dw):
              C=np.kron(A,np.eye(n))-np.kron(np.eye(n),A.T); rows.append(C@K)
          rows.append(np.kron(np.eye(n),Wp.T)@K)   # Wfull @ Wp = 0
          M=np.vstack(rows); sv=np.linalg.svd(M,compute_uv=False)
          out.append(f"k={k}: free dims of w = {d*d-(sv>1e-9*sv[0]).sum()}")
      print(f"L={L}: "+"  ".join(out),flush=True)
