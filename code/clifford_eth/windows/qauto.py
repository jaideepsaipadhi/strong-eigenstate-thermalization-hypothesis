import sys,numpy as np,time
circ=sys.argv[1];Wb=int(sys.argv[2])
sys.argv=['x',circ,'1']
exec(open('/tmp/cl/gen_ss.py').read().split('T0=time.time()')[0])
def f(st):
  s=ext(st,4);return tuple(len(x)%2 for x in s)
idx=[(i,e) for i in range(4) for e in range(-Wb,Wb+1)];n=len(idx);pos={p:j for j,p in enumerate(idx)}
Kc=300
cols=[]
for (i,e) in idx:
  st=[set() for _ in range(4)];st[i]={e};S=ext(st,Kc);cols.append([1 if 0 in S[k] else 0 for k in range(Kc)])
A=np.array(cols,dtype=np.uint8)  # n x Kc ; want combos c with c A = 0
aug=np.concatenate([A,np.eye(n,dtype=np.uint8)],1);r=0
for c in range(Kc):
  p=[i for i in range(r,n) if aug[i,c]]
  if not p: continue
  aug[[r,p[0]]]=aug[[p[0],r]]
  for i in range(n):
    if i!=r and aug[i,c]: aug[i]^=aug[r]
  r+=1
Bv=aug[r:,Kc:]  # basis vectors in coordinate space (d x n)
d=Bv.shape[0];print(circ,'box',Wb,'dim',d,flush=True)
def tup(vec):
  st=[set() for _ in range(4)]
  for j in np.nonzero(vec)[0]: i,e=idx[j];st[i].add(e)
  return tuple(frozenset(x) for x in st)
def coords(t):
  v=np.zeros(n,dtype=np.uint8)
  for i in range(4):
    for e in t[i]:
      if abs(e)>Wb: return None
      v[pos[(i,e)]]=1
  # solve c Bv = v
  M_=np.concatenate([Bv.T,v[:,None]],1).copy();m=M_.shape[0];rr=0;piv=[]
  for c in range(d):
    p=[i for i in range(rr,m) if M_[i,c]]
    if not p: continue
    M_[[rr,p[0]]]=M_[[p[0],rr]]
    for i in range(m):
      if i!=rr and M_[i,c]: M_[i]^=M_[rr]
    piv.append(c);rr+=1
  if M_[rr:,d].any(): return 'notinspan'
  sol=np.zeros(d,dtype=np.uint8)
  for k,c in enumerate(piv): sol[c]=M_[k,d]
  return sol
Dm=[np.zeros((d,d),dtype=np.uint8) for _ in range(2)];F=np.zeros((d,4),dtype=np.uint8)
for b in range(d):
  t=tup(Bv[b])
  F[b]=f(t)
  for dd in (0,1):
    c=coords(D(t,dd))
    if c is None or isinstance(c,str): print('box not invariant',c);sys.exit()
    Dm[dd][b]=c
print('box invariant: yes',flush=True)
# all 2^d states
N=1<<d;states=np.arange(N,dtype=np.int64)
bits=((states[:,None]>>np.arange(d))&1).astype(np.uint8)
def apply(Mx):
  out=(bits.astype(np.int64)@Mx.astype(np.int64))&1
  return (out*(1<<np.arange(d))).sum(1)
nx0=apply(Dm[0]);nx1=apply(Dm[1]);acc=(((bits.astype(np.int64)@F.astype(np.int64))&1).sum(1)>0)
np.savez('/tmp/cl/qauto_%s.npz'%circ,nx0=nx0,nx1=nx1,acc=acc)
print('transitions built',flush=True)
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
# live = can reach acc (reverse BFS)
rev=csr_matrix((np.ones(2*N),(np.concatenate([nx0,nx1]),np.concatenate([states,states]))),shape=(N,N))
live=acc.copy();front=np.nonzero(acc)[0]
while len(front):
  nb=rev[front].indices;nb=nb[~live[nb]];nb=np.unique(nb);live[nb]=True;front=nb
L=np.nonzero(live)[0];print('live',len(L),flush=True)
G=csr_matrix((np.ones(2*N),(np.concatenate([states,states]),np.concatenate([nx0,nx1]))),shape=(N,N))
sub=G[L][:,L]
ncomp,lab=connected_components(sub,directed=True,connection='strong')
# edges inside comps
rows,cols_=sub.nonzero();inside=lab[rows]==lab[cols_]
ecount=np.bincount(lab[rows[inside]],minlength=ncomp);size=np.bincount(lab,minlength=ncomp)
# count multiplicity edges too (nx0==nx1 duplicates collapse in csr sum: use data)
data=np.asarray(sub[rows,cols_]).ravel()
ecount=np.bincount(lab[rows[inside]],weights=data[inside],minlength=ncomp)
cyclic=ecount>=size
branching=ecount>size
print('SCCs',ncomp,'cyclic',int(cyclic.sum()),'branching (exp growth)',int(branching.sum()),flush=True)
# chained cycles: condensation DAG, longest number of cyclic comps on a path
import collections
cd=collections.defaultdict(set)
for a,b in zip(lab[rows[~inside]],lab[cols_[~inside]]): cd[a].add(b)
order=[];vis=np.zeros(ncomp,bool)
import sys as s_;s_.setrecursionlimit(10**6)
best=np.zeros(ncomp,int)
memo={}
def bestc(c):
  if c in memo: return memo[c]
  v=int(cyclic[c])+max([bestc(x) for x in cd[c]] or [0]);memo[c]=v;return v
mx=max(bestc(c) for c in range(ncomp))
print('max cyclic SCCs on one path:',mx,'=> bounded exceptions for ALL CT-vanishing box states' if (mx<=1 and branching.sum()==0) else '=> NOT slender')
