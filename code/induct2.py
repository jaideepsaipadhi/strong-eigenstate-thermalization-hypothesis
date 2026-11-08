import numpy as np, sys
from generation import layer, hop, dw, pi_op
from gen_top import down, closure
def flip(L,k):   # M_k -> M_{L-k}, subset -> complement
    S,_=layer(L,k); T,idx=layer(L,L-k); F=np.zeros((len(T),len(S)))
    for a,s in enumerate(S): F[idx[tuple(x for x in range(L) if x not in s)],a]=1
    return F
def solve(L,k,use_above=True):
    H,Dw=hop(L,k),dw(L,k); Wp=closure(pi_op(L,k),[H,Dw])
    u,s,vh=np.linalg.svd(down(L,k)); S=vh[(s>1e-9).sum():].T; d=S.shape[1]; n=S.shape[0]
    K=np.kron(S,S); rows=[]
    for A in (H,Dw): rows.append((np.kron(A,np.eye(n))-np.kron(np.eye(n),A.T))@K)
    rows.append(np.kron(np.eye(n),Wp.T)@K)                       # W vanishes on generated-from-below
    Pdn=pi_op(L,k).T                                              # Pi^dagger : M_k -> M_{k-2}
    rows.append(np.kron(Pdn,np.eye(n))@K)                        # Pi^dag W = 0
    if use_above and k+2<=L:
        Pup=pi_op(L,k+2)                                          # M_k -> M_{k+2}
        if L-(k+2)<k: rows.append(np.kron(Pup,np.eye(n))@K)       # folds to known layer: Pi W = 0
        elif L-(k+2)==k:                                          # folds onto itself: F W F^T Pi = Pi W
            F=flip(L,k+2)                                         # M_{k+2} -> M_k ; y_{k+2} = F^T y_k F
            # vec(F^T W F Pi) - vec(Pi W): W is n x n on M_k; F^T W F is on M_{k+2}
            A1=np.kron(F.T,(F@Pup).T)                             # vec(F^T W (F Pi)) = kron(F^T,(F Pi)^T) vec(W)
            A2=np.kron(Pup,np.eye(n))                             # vec(Pi W)
            rows.append((A1-A2)@K)
    M=np.vstack(rows); sv=np.linalg.svd(M,compute_uv=False)
    return d*d-(sv>1e-9*sv[0]).sum()
if __name__=='__main__':
  for L in [int(a) for a in sys.argv[1:]]:
      print(f"L={L}: "+"  ".join(f"k={k}: free(w)={solve(L,k)}" for k in range(3,L//2+1)),flush=True)
