# Lemma A' test on the k=2 (pair) layer: Y on C^{pairs} with
#   [Y,O1]=[Y,O2]=0 (Y in image of C[S_L]), [Y,Adj]=0 (preserves domain-wall count), [Y,C]=0 (rotation)
# compare solution dimension with the dihedral image restricted to pairs (commuting with C).
import numpy as np, itertools, sys, scipy.linalg as sla
def nulldim(mats,p):
    G=np.zeros((p*p,p*p))
    for A in mats:
        M=np.kron(A,np.eye(p))-np.kron(np.eye(p),A.T); G+=M.T@M
    w=np.linalg.eigvalsh(G); return int((w<1e-9*w.max()).sum())
if __name__=='__main__':
  for L in [int(a) for a in sys.argv[1:]]:
      P=list(itertools.combinations(range(L),2)); idx={q:i for i,q in enumerate(P)}; p=len(P)
      O1=np.zeros((p,p)); O2=np.zeros((p,p)); Adj=np.zeros((p,p)); C=np.zeros((p,p)); R=np.zeros((p,p))
      for a,q in enumerate(P):
          Adj[a,a]= 1.0 if (q[1]-q[0])%L in (1,L-1) else 0.0
          C[idx[tuple(sorted(((q[0]+1)%L,(q[1]+1)%L)))],a]=1
          R[idx[tuple(sorted(((-q[0])%L,(-q[1])%L)))],a]=1
          for b,r in enumerate(P):
              s=len(set(q)&set(r)); O1[a,b]=(s==1); O2[a,b]=(s==0)
      d=nulldim([O1,O2,Adj,C],p)
      # dihedral image restricted to pairs, commuting with C: span of C^k and R C^k projected; compute dim of {Z in span D_L image : [Z,C]=0}
      G=[np.linalg.matrix_power(C,k) for k in range(L)]+[R@np.linalg.matrix_power(C,k) for k in range(L)]
      B=np.array([g.ravel() for g in G]).T; Q,_=np.linalg.qr(B); Q=Q[:,np.abs(np.diag(_))>1e-9] if False else sla.orth(B)
      # restrict span to those commuting with C
      K=np.array([(np.kron(C,np.eye(p))-np.kron(np.eye(p),C.T))@Q[:,i] for i in range(Q.shape[1])]).T
      s=np.linalg.svd(K,compute_uv=False); ddih=int((s<1e-9*max(s.max(),1)).sum())
      print(f"L={L}: pairs={p}  solutions on pair layer = {d}   dihedral image commuting with C = {ddih}",flush=True)
