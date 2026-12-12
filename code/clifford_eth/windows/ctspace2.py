import sys
sys.argv=['x',sys.argv[1],'1']
exec(open('/tmp/cl/gen_ss.py').read().split('T0=time.time()')[0])
import numpy as np
def back(st,n):
  s=[set(x) for x in st]
  for _ in range(n):
    p=set(s[3])
    for k,c in ((3,2),(2,1),(1,0)): p^=mul(coef[k],s[c])
    s=[p]+s
  return s  # s[0]=R_{-n}
def rank2(rows):
  A=np.array(rows,dtype=np.uint8);r=0
  for c in range(A.shape[1]):
    p=[i for i in range(r,A.shape[0]) if A[i,c]]
    if not p: continue
    A[[r,p[0]]]=A[[p[0],r]]
    for i in range(A.shape[0]):
      if i!=r and A[i,c]: A[i]^=A[r]
    r+=1
  return r
def dims(W,K):
  idx=[(i,e) for i in range(4) for e in range(-W,W+1)]
  E=range(-6*W-40,6*W+41)
  feats=[]
  for (i,e) in idx:
    st=[set() for _ in range(4)];st[i]={e}
    S=ext(st,K);Bk=back(st,4)  # Bk[0..3]=R_{-4..-1}
    f=[1 if 0 in S[k] else 0 for k in range(K)]
    sym=[]
    for k in range(1,5):
      Rm=Bk[4-k];Rp={-x for x in S[k]}
      d=Rm^Rp
      sym+= [1 if x in d else 0 for x in E]
    Rz=S[0];d0=Rz^{-x for x in Rz}
    sym+=[1 if x in d0 else 0 for x in E]
    feats.append(f+sym)
  n=len(idx);A=np.array(feats,dtype=np.uint8).T
  return n-rank2(A)
for W in (4,6,8,10):
  print(sys.argv[1],'W',W,'dim with Hermitian symmetry:',dims(W,80),flush=True)
def basis(W,K):
  idx=[(i,e) for i in range(4) for e in range(-W,W+1)]
  E=range(-6*W-40,6*W+41);feats=[]
  for (i,e) in idx:
    st=[set() for _ in range(4)];st[i]={e}
    S=ext(st,K);Bk=back(st,4)
    f=[1 if 0 in S[k] else 0 for k in range(K)]
    sym=[]
    for k in range(1,5):
      d=Bk[4-k]^{-x for x in S[k]};sym+=[1 if x in d else 0 for x in E]
    d0=S[0]^{-x for x in S[0]};sym+=[1 if x in d0 else 0 for x in E]
    feats.append(f+sym)
  # nullspace of A (rows=features of basis elems): find combos with zero feature vector
  A=np.array(feats,dtype=np.uint8);n=len(idx)
  aug=np.concatenate([A,np.eye(n,dtype=np.uint8)],axis=1);r=0;m=A.shape[1]
  for c in range(m):
    p=[i for i in range(r,n) if aug[i,c]]
    if not p: continue
    aug[[r,p[0]]]=aug[[p[0],r]]
    for i in range(n):
      if i!=r and aug[i,c]: aug[i]^=aug[r]
    r+=1
  out=[]
  for i in range(r,n):
    comb=aug[i,m:];st=[set() for _ in range(4)]
    for j,(ii,e) in enumerate(idx):
      if comb[j]: st[ii]^={e}
    out.append(tuple(frozenset(x) for x in st))
  return out
B=basis(10,80)
for s in B:
  print('basis elem',[sorted(x) for x in s],' D0s==s:',D(s,0)==s,' D1s==0:',all(len(x)==0 for x in D(s,1)))
