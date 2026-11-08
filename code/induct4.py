import numpy as np
from generation import layer, hop, dw, pi_op
from gen_top import down, closure
from induct2 import flip
from induct3 import c1_op
def top(L,k):
    u,s,vh=np.linalg.svd(down(L,k)); return vh[(s>1e-9).sum():].T
def base_rows(L,k,K,n):
    H,Dw=hop(L,k),dw(L,k); rows=[]
    for A in (H,Dw): rows.append((np.kron(A,np.eye(n))-np.kron(np.eye(n),A.T))@K)
    Wp=closure(np.hstack([pi_op(L,k),c1_op(L,k)]),[H,Dw]); rows.append(np.kron(np.eye(n),Wp.T)@K)
    for Bd in (pi_op(L,k).T,c1_op(L,k).T): rows.append(np.kron(Bd,np.eye(n))@K)
    return rows
def fold_rows(L,k,B,K,n):   # B: M_k -> M_{L-k} (creation that lands in the mirror layer); y_{L-k}=F^T... use flip F: M_{L-k}->M_k
    F=flip(L,L-k)            # M_{L-k} -> M_k
    m=B.shape[0]
    # y_{L-k} = F^T W F ; constraint F^T W F B = B W  (matrices m x n)
    A1=np.kron(F.T,(F@B).T); A2=np.kron(B,np.eye(n)); return [(A1-A2)@K]
# L=7, k=3: C1 maps M_3 -> M_4 = mirror of M_3
L,k=7,3; S=top(L,k); n=S.shape[0]; d=S.shape[1]; K=np.kron(S,S)
rows=base_rows(L,k,K,n)+fold_rows(L,k,c1_op(L,k+1),K,n)
sv=np.linalg.svd(np.vstack(rows),compute_uv=False); print(f"L=7 k=3 with self-fold: free(w) = {d*d-(sv>1e-9*sv[0]).sum()}")
# L=8 joint layers 3,4: unknowns W3 (on S_top(3)), W4 (on S_top(4)); layer5 = mirror(3), layer 6 = mirror(2) known
L=8; S3,S4=top(L,3),top(L,4); n3,n4=S3.shape[0],S4.shape[0]; d3,d4=S3.shape[1],S4.shape[1]
K3,K4=np.kron(S3,S3),np.kron(S4,S4); N3,N4=d3*d3,d4*d4
def pad(R,which):
    Z3=np.zeros((R.shape[0],N3)); Z4=np.zeros((R.shape[0],N4))
    return np.hstack([R,Z4]) if which==3 else np.hstack([Z3,R])
rows=[pad(r,3) for r in base_rows(L,3,K3,n3)]
# layer 4: in-layer commutation, and annihilators into layer 2 (known) via Pi^dag; C1^dag into layer3 couples: C1^dag W4 = W3 C1^dag
H4,D4=hop(L,4),dw(L,4)
for A in (H4,D4): rows.append(pad((np.kron(A,np.eye(n4))-np.kron(np.eye(n4),A.T))@K4,4))
rows.append(pad(np.kron(pi_op(L,4).T,np.eye(n4))@K4,4))                      # Pi^dag W4 = 0 (layer 2 known)
C=c1_op(L,4)                                                                   # M3 -> M4
# y4 C = C y3  ->  W4 C - C W3 = 0
rows.append(np.hstack([-np.kron(C,np.eye(n3))@K3, np.kron(np.eye(n4),C.T)@K4]))
# y2-level: Pi: M2 -> M4 with y2 = g: W4 Pi = 0
rows.append(pad(np.kron(np.eye(n4),pi_op(L,4).T)@K4,4))
# layer 5 = mirror of layer 3: C1: M4 -> M5, y5 = F^T W3 F : F^T W3 F C = C W4
F=flip(L,5); C45=c1_op(L,5)
rows.append(np.hstack([np.kron(F.T,(F@C45).T)@K3, -np.kron(C45,np.eye(n4))@K4]))
# Pi: M3 -> M5 : F^T W3 F Pi = Pi W3
rows.append(pad(fold_rows(L,3,pi_op(L,5),K3,n3)[0],3))
sv=np.linalg.svd(np.vstack(rows),compute_uv=False); print(f"L=8 joint layers 3,4: free = {N3+N4-(sv>1e-9*sv[0]).sum()}")
