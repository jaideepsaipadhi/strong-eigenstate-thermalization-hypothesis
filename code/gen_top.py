import numpy as np, itertools, sys
from math import comb
from generation import layer, hop, dw, pi_op
def down(L,k):  # M_k -> M_{k-1}
    S1,_=layer(L,k); S0,idx=layer(L,k-1); D=np.zeros((len(S0),len(S1)))
    for a,s in enumerate(S1):
        for x in s: D[idx[tuple(y for y in s if y!=x)],a]+=1
    return D
def closure(W,ops):
    r=np.linalg.matrix_rank(W); B=np.linalg.svd(W,full_matrices=False)[0][:,:r]
    while True:
        u,s,_=np.linalg.svd(np.hstack([B]+[O@B for O in ops]),full_matrices=False); r2=(s>1e-9*s[0]).sum()
        if r2==B.shape[1]: return B
        B=u[:,:r2]
if __name__=="__main__":
  for L in [int(a) for a in sys.argv[1:]]:
    out=[]
    for k in range(3,L//2+1):
        Wp=closure(pi_op(L,k),[hop(L,k),dw(L,k)])
        D=down(L,k); u,s,vh=np.linalg.svd(D); Stop=vh[(s>1e-9).sum():].T          # highest-weight space
        perp=np.eye(Wp.shape[0])-Wp@Wp.T
        M=perp@Stop; bad=Stop.shape[1]-np.linalg.matrix_rank(np.hstack([Wp,Stop]))+Wp.shape[1]
        # dim(Stop ∩ Wp^perp) = nullity of Wp^T Stop
        sv=np.linalg.svd(Wp.T@Stop,compute_uv=False); dang=Stop.shape[1]-(sv>1e-9).sum()
        out.append(f"k={k}: dim S_top={Stop.shape[1]}, dangerous={dang}")
    print(f"L={L}: "+"  ".join(out),flush=True)
