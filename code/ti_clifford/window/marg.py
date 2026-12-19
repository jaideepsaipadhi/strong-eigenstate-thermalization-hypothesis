import sys,random,numpy as np,time;sys.path.insert(0,'.')
sys.argv=["x","0","0","0"];exec(open("lin_rand.py").read().split("D=int(sys.argv[1])")[0])
exec(open("spec.py").read().split("random.seed(7)")[0].split("exec(open(\"lin_rand.py\")")[0]) if False else None
from lin import gf2rank
import itertools
exec(open("spec.py").read().split("random.seed(7)")[0].replace('sys.argv=["x","0","0","0"];exec(open("lin_rand.py").read().split("D=int(sys.argv[1])")[0])',''))
import sympy as sp
Y=sp.symbols('y')
def squarefree(Mx):
  cp=charpoly(Mx);R=set()
  for c in cp: R^=set(c)
  if not R: return False
  lo=min(R);fp=sp.Poly(sum(Y**(e-lo) for e in R),Y,modulus=2)
  return all(m==1 for h,m in sp.factor_list(fp.as_expr(),modulus=2)[1])
random.seed(31)
strings=[]
rs=random.Random(5)
while len(strings)<24:
  pairs=tuple(sorted({(rs.randint(0,2),rs.randint(0,3)) for _ in range(rs.randint(1,5))}))
  if pairs not in strings: strings.append(pairs)
t0=time.time();rows=[]
while time.time()-t0<420:
  D=random.choice((12,16));Mx=circuit(D)
  sf=squarefree(Mx)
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
  vals=[]
  for pr in strings:
    v=[0]*4
    for (c,comp) in pr: v[comp]^=1<<(OFF+c)
    vals.append(tovec(P(Qc.Bs(v,R=150))))
  m=gf2rank(np.array(vals+[tovec(P(Qc.Bs([1<<OFF if k==i else 0 for k in range(4)],R=150))) for i in range(4)],dtype=np.uint8))
  zeros=sum(1 for x in vals if not x.any())
  rows.append((D,sf,m,zeros))
import collections
for sf in (True,False):
  sub=[r for r in rows if r[1]==sf]
  if not sub: continue
  z=sum(r[3] for r in sub);n=len(sub)*len(strings)
  exp=sum(len(strings)*2.0**(-r[2]) for r in sub)
  print(f"squarefree={sf}: circuits {len(sub)}, zero events {z}/{n} = {z/n:.4f}; random-model expectation (using span dim of these classes) {exp:.2f}")
