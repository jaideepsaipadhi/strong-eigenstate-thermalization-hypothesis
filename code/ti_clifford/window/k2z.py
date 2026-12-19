import sys,random,numpy as np,time,itertools;sys.path.insert(0,'.')
sys.argv=["x","0","0","0"];exec(open("lin_rand.py").read().split("D=int(sys.argv[1])")[0])
from lin import gf2rank
def build(layers):
  M=[[set() for _ in range(4)] for _ in range(4)]
  for c in range(4):
    v=[set() for _ in range(4)];v[c].add(0)
    for A,sh in layers:
      w=[set() for _ in range(4)]
      for a in range(4):
        for b in range(4):
          if A[a][b]: w[a]^=v[b]
      for q in range(2):
        for comp in (q,2+q): w[comp]={e+sh[q] for e in w[comp]}
      v=w
    for a in range(4): M[a][c]=v[a]
  return [[frozenset(x) for x in row] for row in M]
# all symplectic 4x4
SP=[]
for bits in range(1<<16):
  A=[[(bits>>(4*i+j))&1 for j in range(4)] for i in range(4)]
  ok=True
  for i in range(4):
    for j in range(4):
      ci=[A[k][i] for k in range(4)];cj=[A[k][j] for k in range(4)]
      if om(ci,cj)!=om([int(k==i) for k in range(4)],[int(k==j) for k in range(4)]): ok=False;break
    if not ok: break
  if ok: SP.append(A)
print("Sp(4,2) size",len(SP),flush=True)
random.seed(77)
def classes(Mx,strs):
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
  out=[]
  for pr in strs:
    v=[0]*4
    for (c,comp) in pr: v[comp]^=1<<(OFF+c)
    out.append(tovec(P(Qc.Bs(v,R=150))))
  return out

strs=[((0,0),(1,2))]
basis=[((0,i),) for i in range(4)]+[((0,i),(1,j)) for i in range(4) for j in range(4)]
t0=time.time()
while True:
  lay=[(randsp(),[random.randint(-1,1) for _ in range(2)]) for _ in range(14)]
  if sum(s for _,sh in lay for s in sh)==0: break
vals=[];ms=[];zeros=0;ZP=[]
N=0
while time.time()-t0<300:
  A1=random.choice(SP);A2=random.choice(SP)
  Mx=build(lay+[(A1,[1,0]),(A2,[-1,0])])
  try: cl=classes(Mx,strs+(basis if N<6 else []))
  except AssertionError: continue
  if N<6: ms.append(gf2rank(np.array(cl,dtype=np.uint8)))
  vals.append(cl[0].tobytes());zeros+=int(not cl[0].any());N+=1
  if not cl[0].any(): ZP.append((A1,A2))
from collections import Counter
c=Counter(vals);pairs=sum(v*(v-1)//2 for v in c.values());tot=N*(N-1)//2
print(f"k=2, prefix depth 14: N={N}, distinct={len(c)}, collision rate {pairs}/{tot}={pairs/tot:.5f}, 1/720^2={1/720**2:.2e}, m' samples {ms} -> 2^-m'={[2.0**-m for m in ms]}, zeros {zeros}")

def mm(A,B): return [[sum(A[i][k]*B[k][j] for k in range(4))%2 for j in range(4)] for i in range(4)]
I4=[[int(i==j) for j in range(4)] for i in range(4)]
for A1,A2 in ZP:
  # image of the string's local Paulis under A1 (x0 at cell0 = e0 ; z0? comp2) ; record A1 col0, A1 col2, product
  print("A1=",A1,"A2=",A2,"A2A1=",mm(A2,A1),"A2A1==I",mm(A2,A1)==I4)
