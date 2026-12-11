import sys;sys.path.insert(0,'/tmp/cl')
src=open('/tmp/cl/mech.py').read()
exec(src.split("Mo=[[")[0])
import itertools,numpy as np
exec(src[src.index("def mv"):src.index("chi=det_lam()")].replace("M[","MM[") .replace("def mv(MM,v)","def mv(M,v)"))
def setup(Mo):
  global M
  M=[[frozenset(Mo[r][c]) for c in range(4)] for r in range(4)]
def det_lam2(M):
  E=[[{0:M[r][c]} for c in range(4)] for r in range(4)]
  for i in range(4): E[i][i]={0:M[i][i],1:One}
  def pmul(a,b):
    r={}
    for i,x in a.items():
      for j,y in b.items(): r[i+j]=pa(r.get(i+j,Z),pm(x,y))
    return r
  tot={}
  for perm in itertools.permutations(range(4)):
    t={0:One}
    for i in range(4): t=pmul(t,E[i][perm[i]])
    for k,x in t.items(): tot[k]=pa(tot.get(k,Z),x)
  return tot
def frob(p,k): return frozenset(i*k for i in p)
def rref(A):
  A=A.copy()%2;piv=[];row=0
  for col in range(A.shape[1]):
    nz=[i for i in range(row,A.shape[0]) if A[i,col]]
    if not nz: continue
    A[[row,nz[0]]]=A[[nz[0],row]]
    for i in range(A.shape[0]):
      if i!=row and A[i,col]: A[i]^=A[row]
    piv.append(col);row+=1
  return A[:row],piv
def span_dim(M,p=4,mmax=4):
  chi=det_lam2(M);C={k:frob(chi.get(k,Z),p) for k in range(5)}
  W=[(i,m) for i in range(4) for m in range(-mmax,mmax+1)];r=[One,Z,Z,Z];vecs=[]
  for n in range(300):
    vecs.append([1 if p*m in r[i] else 0 for (i,m) in W])
    top=r[3];r=[pm(top,C[0]),pa(r[0],pm(top,C[1])),pa(r[1],pm(top,C[2])),pa(r[2],pm(top,C[3]))]
  return len(rref(np.array(vecs,dtype=np.uint8))[1]),len(W)
from drive import *
import random,collections
random.seed(5);out=collections.Counter()
Va=np.kron(I2,S@H)@iSW;Vb=np.kron(S@H,S@H)@iSW
Mv=Mmat(stim.Tableau.from_unitary_matrix(Va,endian='big'),stim.Tableau.from_unitary_matrix(Vb,endian='big'))
print('VaVb p=2,4,8:',[span_dim([[frozenset(Mv[r][c]) for c in range(4)] for r in range(4)],p) for p in (2,4,8)])
for t in range(40):
  Mo=Mmat(stim.Tableau.random(2),stim.Tableau.random(2));MM=[[frozenset(Mo[r][c]) for c in range(4)] for r in range(4)]
  k,_=threshold(Mo);d=[span_dim(MM,p)[0] for p in (2,4)]
  out[(k,tuple(d))]+=1
print('random circuits (k*, span dims for p=2,4 out of 36):',dict(out))
