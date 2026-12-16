# Linear structure of descent on the box space: dim V, dim V_inv (Fitting), dim K (max <D0,D1>-invariant in ker CT), dim K∩V_inv
import sys,numpy as np;sys.path.insert(0,'.')
from wincert import *
def gf2rank(A):
  A=A.copy()%2;r=0;rows,cols=A.shape
  for c in range(cols):
    p=None
    for i in range(r,rows):
      if A[i,c]: p=i;break
    if p is None: continue
    A[[r,p]]=A[[p,r]]
    for i in range(rows):
      if i!=r and A[i,c]: A[i]^=A[r]
    r+=1
    if r==rows: break
  return r
def nullspace(A):  # rows of basis of {x: A x = 0}
  A=A.copy()%2;rows,cols=A.shape;piv=[];r=0
  for c in range(cols):
    p=None
    for i in range(r,rows):
      if A[i,c]: p=i;break
    if p is None: continue
    A[[r,p]]=A[[p,r]]
    for i in range(rows):
      if i!=r and A[i,c]: A[i]^=A[r]
    piv.append(c);r+=1
  free=[c for c in range(cols) if c not in piv];N=[]
  for f in free:
    x=np.zeros(cols,dtype=np.uint8);x[f]=1
    for i,c in enumerate(piv):
      if A[i,f]: x[c]=1
    N.append(x)
  return np.array(N,dtype=np.uint8).reshape(len(N),cols)
def analyse(M,B=None):
  Q=QCA(M);r=Q.r
  rho=max(abs(e) for row in M for x in row for e in x)
  B=B or 4*rho+2
  idx=[(i,e) for i in range(r) for e in range(-B,B+1)];pos={p:j for j,p in enumerate(idx)};n=len(idx)
  def tov(st):
    v=np.zeros(n,dtype=np.uint8)
    for i,S in enumerate(st):
      for e in S:
        if (i,e) not in pos: return None
        v[pos[(i,e)]]^=1
    return v
  Dm=[]
  for d in (0,1):
    cols=[]
    for (i,e) in idx:
      st=tuple(frozenset([e]) if k==i else frozenset() for k in range(r))
      w=tov(Q.D(st,d))
      if w is None: return None
      cols.append(w)
    Dm.append(np.array(cols,dtype=np.uint8).T)   # n x n, column j = D(basis j)
  D0,D1=Dm
  # Fitting: V_inv = image of D0^N
  P=np.eye(n,dtype=np.uint8);ranks=[]
  for k in range(3*n):
    P=(D0.astype(int)@P)%2;rk=gf2rank(P.astype(np.uint8));ranks.append(rk)
    if len(ranks)>3 and ranks[-1]==ranks[-2]==ranks[-3]: break
  dinv=ranks[-1];Vinv=P.astype(np.uint8)   # columns span V_inv
  # CT functional: first component's coefficient at exponent 0
  ct=np.zeros(n,dtype=np.uint8);ct[pos[(0,0)]]=1
  # K: iterate  K = {x : ct.x=0, D0 x in K, D1 x in K}; represent K by constraint rows C (x in K iff C x = 0)
  C=ct.reshape(1,n)
  for it in range(4*n):
    C2=np.vstack([C,(C.astype(int)@D0)%2,(C.astype(int)@D1)%2]).astype(np.uint8)
    if gf2rank(C2)==gf2rank(C): break
    C=C2
  dK=n-gf2rank(C)
  # K ∩ V_inv : x = Vinv y with C Vinv y = 0
  CV=(C.astype(int)@Vinv.astype(int))%2
  dKV=dinv-gf2rank(np.vstack([CV.astype(np.uint8)]) ) if dinv>0 else 0
  # careful: Vinv columns may be dependent; compute via basis of column space
  return dict(n=n,dinv=dinv,dK=dK,dKVinv=dim_inter(C,Vinv,dinv))
def dim_inter(C,Vinv,dinv):
  # basis of column space of Vinv
  cols=Vinv.T.copy();basis=[];
  A=np.zeros((0,cols.shape[1]),dtype=np.uint8)
  for c in cols:
    T=np.vstack([A,c]) if len(A) else c.reshape(1,-1)
    if gf2rank(T)>len(A): A=T
  CB=(C.astype(int)@A.T.astype(int))%2
  return A.shape[0]-gf2rank(CB.astype(np.uint8))
