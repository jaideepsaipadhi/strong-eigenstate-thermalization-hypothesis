import sys,random,numpy as np,itertools;sys.path.insert(0,'.')
sys.argv=["x","0","0","0"];exec(open("lin_rand.py").read().split("D=int(sys.argv[1])")[0])
from lin import gf2rank
def rref(A):
  A=A.copy()%2;r=0;piv=[]
  for c in range(A.shape[1]):
    p=[i for i in range(r,A.shape[0]) if A[i,c]]
    if not p: continue
    A[[r,p[0]]]=A[[p[0],r]]
    for i in range(A.shape[0]):
      if i!=r and A[i,c]: A[i]^=A[r]
    piv.append(c);r+=1
  return A[:r],piv
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 5)
for D,t in [(12,0),(12,1),(16,0)]:
  Mx=circuit(D);res=analyse(Mx)
  if res is None: continue
  Qc=QCA(Mx);B=60
  idx=[(i,e) for i in range(4) for e in range(-B,B+1)];pos={p:j for j,p in enumerate(idx)}
  def tovec(st):
    v=np.zeros(len(idx),dtype=np.uint8)
    for i,S in enumerate(st):
      for e in S:
        if (i,e) in pos: v[pos[(i,e)]]^=1
    return v
  def P(st):
    for _ in range(120): st=Qc.D(st,0)
    return st
  # all strings of width<=2 cells (2^8-1)
  vs=[];ins=[]
  for bits in range(1,256):
    v=[0]*4
    for c in range(2):
      for comp in range(4):
        if bits>>(4*c+comp)&1: v[comp]^=1<<(OFF+c)
    vs.append(tovec(P(Qc.Bs(v,R=150))));ins.append(bits)
  Vm=np.array(vs);Bs,piv=rref(Vm);m=len(piv)
  X=Vm[:,piv]  # coordinates in pivot basis
  mons=[np.ones(len(X),dtype=np.uint8)]+[X[:,i] for i in range(m)]+[X[:,i]&X[:,j] for i,j in itertools.combinations(range(m),2)]
  Mo=np.array(mons).T
  rk=gf2rank(Mo)
  nz=sum(1 for x in X if x.any())
  print(f"D{D}: dimV_inv={res['dinv']} span={m} distinct images={len({tuple(x) for x in X})}/255 zero images={255-nz}  quad-monomial rank={rk}/{Mo.shape[1]}",flush=True)
