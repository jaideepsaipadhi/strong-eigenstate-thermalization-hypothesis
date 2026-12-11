# Laurent polys over F2 as frozensets of exponents
def pm(a,b):
  r=set()
  for i in a:
    for j in b: r^={i+j}
  return frozenset(r)
def pa(*xs):
  r=set()
  for x in xs: r^=set(x)
  return frozenset(r)
def bar(a): return frozenset(-i for i in a)
Z=frozenset();One=frozenset({0})
# M for VaVb (rows x0',z0',x1',z1'; entries offsets) from drive.Mmat
Mo=[[[-1], [], [0], [0]], [[], [-1], [0, 1], [0, 1]], [[], [], [1], [1]], [[-1, 0], [0], [0, 1], [0]]]
M=[[frozenset(Mo[r][c]) for c in range(4)] for r in range(4)]
def mv(M,v): return [pa(*[pm(M[r][c],v[c]) for c in range(4)]) for r in range(4)]
def mm(A,B): return [[pa(*[pm(A[r][k],B[k][c]) for k in range(4)]) for c in range(4)] for r in range(4)]
def form(u,w):  # <u,w> = sum bar(u_x)w_z + bar(u_z)w_x per qubit -> coefficient y^s = commutation of u with tau^s w ... sign conv irrelevant
  return pa(pm(bar(u[0]),w[1]),pm(bar(u[1]),w[0]),pm(bar(u[2]),w[3]),pm(bar(u[3]),w[2]))
def show(p): return '+'.join(f'y^{i}' for i in sorted(p)) or '0'
P={'X':(1,0),'Y':(1,1),'Z':(0,1)}
def vec(word,s0):
  v=[set(),set(),set(),set()]
  for i,c in enumerate(word):
    cell,sub=divmod(s0+i,2);x,z=P[c]
    if x: v[2*sub]^={cell}
    if z: v[2*sub+1]^={cell}
  return [frozenset(s) for s in v]
# char poly of M via Faddeev-free: brute det(lambda I - M) with lambda formal: compute traces of powers (char 2 tricky) -> use direct 4x4 det with polynomial entries in lambda
import itertools
def det_lam():
  # entries as dict lam_power -> laurent poly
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
chi=det_lam();print('char poly of M: ',' + '.join(f'({show(chi[k])}) λ^{k}' for k in sorted(chi) if chi[k]))
for word,s0 in [('XXXXX',1),('YYZYZ',1),('XYYXZ',0),('ZZ',0)]:
  v=vec(word,s0);w=v;print(word,s0)
  for n in range(1,17):
    w=mv(M,w);b=form(v,w)
    if n%4==0 or n<=4: print(f'   b_{n}(y) =',show(b), ' CT=',int(0 in b))

import numpy as np
# Frobenius-twisted char poly for M^4 : coefficients c(y^4)
def frob(p,k): return frozenset(i*k for i in p)
C={k:frob(chi.get(k,Z),4) for k in range(5)}   # monic: C[4]=1
# M^4 = sum_{i<4} C_i M^{4i}  (char 2)
mmax=4;W=[(i,m) for i in range(4) for m in range(-mmax,mmax+1)]
r=[One,Z,Z,Z];vecs=[]
for n in range(400):
  # r(Y): coefficient at Y^m = exponent 4m
  vecs.append([1 if 4*m in r[i] else 0 for (i,m) in W])
  top=r[3];r=[pa(pm(top,C[0])), pa(r[0],pm(top,C[1])), pa(r[1],pm(top,C[2])), pa(r[2],pm(top,C[3]))]
A=np.array(vecs,dtype=np.uint8)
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
Rr,piv=rref(A);print('span of truncated recurrence vectors: dim',len(piv),'of',len(W))
# nullspace (complement) basis
free=[j for j in range(len(W)) if j not in piv];null=[]
for f in free:
  x=np.zeros(len(W),dtype=np.uint8);x[f]=1
  for k,pc in enumerate(piv): x[pc]=Rr[k,f]
  null.append(x)
print('orthogonal complement dim',len(null))
for x in null: print('   ', ' + '.join(f'c[{W[j][0]},{W[j][1]}]' for j in np.nonzero(x)[0]))

import sys;sys.path.insert(0,'/tmp/cl');from drive import strings,threshold,Mmat
import stim
Va=np.kron(I2,S@H)@iSW if False else None
