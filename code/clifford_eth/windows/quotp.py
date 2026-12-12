import sys,numpy as np
import os;sys.argv=['x',os.environ.get('CIRC','four_layer_window5_circuit'),'1']
exec(open('/tmp/cl/gen_ss.py').read().split('T0=time.time()')[0])
Wb=int(os.environ.get('BOX','12'));idx=[(i,e) for i in range(4) for e in range(-Wb,Wb+1)];n=len(idx);pos={p:j for j,p in enumerate(idx)}
def tup(vec):
  st=[set() for _ in range(4)]
  for j in np.nonzero(vec)[0]: i,e=idx[j];st[i].add(e)
  return tuple(frozenset(x) for x in st)
def tovec(t):
  v=np.zeros(n,dtype=np.uint8)
  for i in range(4):
    for e in t[i]: v[pos[(i,e)]]=1
  return v
E0=np.eye(n,dtype=np.uint8)
D0=np.array([tovec(D(tup(E0[j]),0)) for j in range(n)],dtype=np.uint8)  # row j = image of basis j
Kc=300
CT=np.array([[1 if 0 in S[k] else 0 for k in range(Kc)] for S in (ext([set(x) for x in tup(E0[j])],Kc) for j in range(n))],dtype=np.uint8) # n x Kc
def rank(A):
  A=A.copy()%2;r=0
  for c in range(A.shape[1]):
    p=[i for i in range(r,A.shape[0]) if A[i,c]]
    if not p: continue
    A[[r,p[0]]]=A[[p[0],r]]
    for i in range(A.shape[0]):
      if i!=r and A[i,c]: A[i]^=A[r]
    r+=1
  return r
dimQ=n-rank(CT)
# s with D0 s in Q: CT of D0 s = (D0 @ CT)
dimPre=n-rank((D0.astype(int)@CT.astype(int))%2)
D00=(D0.astype(int)@D0.astype(int))%2
dimPre2=n-rank((D00@CT.astype(int))%2)
print('dim V',n,'dim Q (chain at p=4 level after descent)',dimQ,'| dim{s: D0 s in Q}',dimPre,'| dim{s: D0^2 s in Q}',dimPre2)
# symmetric subspace: constraints R_{-k}(y)=R_k(y^-1), k=0..4 (back recurrence)
def back(st,m):
  s=[set(x) for x in st]
  for _ in range(m):
    p=set(s[3])
    for k,c in ((3,2),(2,1),(1,0)): p^=mul(coef[k],s[c])
    s=[p]+s
  return s
Ex=range(-80,81)
Sym=[]
for j in range(n):
  st=[set(x) for x in tup(E0[j])];S=ext(st,6);Bk=back(st,5)
  row=[]
  for k in range(0,5):
    Rm=Bk[5-k] if k>0 else S[0];d=Rm^{-x for x in S[k]}
    row+=[1 if x in d else 0 for x in Ex]
  Sym.append(row)
Sym=np.array(Sym,dtype=np.uint8)
# basis of symmetric subspace = nullspace of Sym (combos c with c@Sym=0)
def nullbasis(A):
  m=A.shape[0];aug=np.concatenate([A%2,np.eye(m,dtype=np.uint8)],1);r=0;w=A.shape[1]
  for c in range(w):
    p=[i for i in range(r,m) if aug[i,c]]
    if not p: continue
    aug[[r,p[0]]]=aug[[p[0],r]]
    for i in range(m):
      if i!=r and aug[i,c]: aug[i]^=aug[r]
    r+=1
  return aug[r:,w:]
SB=nullbasis(Sym)  # rows: symmetric basis in coords
print('dim V_sym',SB.shape[0])
for i,Mx in enumerate([np.eye(n,dtype=int),D0.astype(int),D00]):
  imgCT=(SB.astype(int)@Mx@CT.astype(int))%2
  print(' within V_sym: dim{s: D0^%d s in Q} ='%i, SB.shape[0]-rank(imgCT.astype(np.uint8)))
# D0 restricted to V_sym in coordinates of SB: find matrix A with SB D0 = A SB
def solve_rows(B,T_):
  # find X with X B = T_ (rows), B full row rank
  m=B.shape[0];res=[]
  for t in T_:
    aug=np.concatenate([B.T%2,t[:,None]%2],1).astype(np.uint8).copy();r=0;piv=[]
    for c in range(m):
      p=[i for i in range(r,aug.shape[0]) if aug[i,c]]
      if not p: continue
      aug[[r,p[0]]]=aug[[p[0],r]]
      for i in range(aug.shape[0]):
        if i!=r and aug[i,c]: aug[i]^=aug[r]
      piv.append(c);r+=1
    assert not aug[r:,m].any()
    x=np.zeros(m,dtype=np.uint8)
    for k,c in enumerate(piv): x[c]=aug[k,m]
    res.append(x)
  return np.array(res)
img=(SB.astype(int)@D0.astype(int))%2
A=solve_rows(SB,img)   # A (42x42): SB_i D0 = sum_j A_ij SB_j
m=A.shape[0];P=np.eye(m,dtype=int)
ranks=[]
for k in range(1,m+2):
  P=(P@A)%2;ranks.append(rank(P.astype(np.uint8)))
print('rank of A^k:',ranks[:12],'... stable',ranks[-1])
inv_dim=ranks[-1]
# order of A on invertible part: smallest L with A^{L} acting as identity on image of A^m
Am=P
L=None;cur=Am.copy()
for l in range(1,5000):
  cur=(cur@A)%2
  if (cur==Am).all(): L=l;break
print('Fitting: dim V_inv',inv_dim,'| D0 period on V_inv',L)
# CT on V_inv: does Q intersect V_inv?
Vinv=Am  # rows spanning? rows of A^m in SB coords -> as vectors in V
Vrows=(Vinv@SB.astype(int))%2
print('dim (V_inv ∩ Q) =', rank(Vrows.astype(np.uint8)) - rank(((Vrows@CT.astype(int))%2).astype(np.uint8)))
