import sys
sys.argv=['x',sys.argv[1],'1']
exec(open('/tmp/cl/gen_ss.py').read().split('T0=time.time()')[0])
import numpy as np
def nullspace_dim(W,K):
  idx=[(i,e) for i in range(4) for e in range(-W,W+1)]
  rows=[]
  # sequence of basis vectors: compute R_k for each basis element, take CT
  cols=[]
  for (i,e) in idx:
    st=[set() for _ in range(4)];st[i]={e}
    S=ext(st,K);cols.append([1 if 0 in S[k] else 0 for k in range(K)])
  A=np.array(cols,dtype=np.uint8).T  # K x n
  # rank over F2
  A=A.copy();r=0;n=A.shape[1];piv=[]
  for c in range(n):
    p=[i for i in range(r,A.shape[0]) if A[i,c]]
    if not p: continue
    A[[r,p[0]]]=A[[p[0],r]]
    for i in range(A.shape[0]):
      if i!=r and A[i,c]: A[i]^=A[r]
    r+=1
  return n-r
for W in (2,4,6,8,12):
  print(sys.argv[1],'W',W,'dim{s: CT R_k=0, k<K}',[nullspace_dim(W,K) for K in (60,120)],flush=True)
