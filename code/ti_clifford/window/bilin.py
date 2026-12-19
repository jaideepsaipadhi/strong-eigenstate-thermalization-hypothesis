import sys,itertools,numpy as np;sys.path.insert(0,'.')
from wincert import *
from lin import gf2rank
rows="""0,1 2 1 1
-2,-1,1 1,2 0,1 -1,0,1
1 1,2 -2,-1,0,1 -1,2
-2,0,1 2 -2,1 0,1""".split('\n')
M=[[frozenset(int(e) for e in c.split(',')) if c!='-' else Z for c in r.split()] for r in rows]
Q=QCA(M);r=Q.r
def xor(a,b): return tuple(x^y for x,y in zip(a,b))
def Pst(st,m=40):
  for _ in range(m): st=Q.D(st,0)
  return st
idx=[(i,e) for i in range(r) for e in range(-30,31)];pos={p:j for j,p in enumerate(idx)}
def tovec(st):
  v=np.zeros(len(idx),dtype=np.uint8)
  for i,S in enumerate(st):
    for e in S: v[pos[(i,e)]]^=1
  return v
for W in (1,2,3):
  N=4*W
  def basis(k):  # bit k: cell k//4, component k%4
    v=[0]*r; v[k%4]=1<<(OFF+k//4); return v
  sig={}
  def S(v): 
    key=tuple(v)
    if key not in sig: sig[key]=Q.Bs(v,R=80)
    return sig[key]
  E=[basis(k) for k in range(N)]
  Bv={}
  for i in range(N):
    for j in range(i,N):
      if i==j: continue
      u,w=E[i],E[j];uw=[a^b for a,b in zip(u,w)]
      beta=xor(xor(S(uw),S(u)),S(w))
      Bv[(i,j)]=tovec(Pst(beta))
  vals=np.array(list(Bv.values()))
  span=gf2rank(vals)
  # matrix of u -> B(u,.) : rows indexed by i, columns (j, coord)
  Mt=[]
  for i in range(N):
    row=[]
    for j in range(N):
      if i==j: row.append(np.zeros(len(idx),dtype=np.uint8))
      else: row.append(Bv[(min(i,j),max(i,j))])
    Mt.append(np.concatenate(row))
  rL=gf2rank(np.array(Mt))
  diag=gf2rank(np.array([tovec(Pst(S(E[i]))) for i in range(N)]))
  print(f"W={W} cells: N={N} string bits | span of cross-term values in V_inv = {span} | rank(u->B(u,.)) = {rL} | span of diagonal Psigma(e_i) = {diag}")
