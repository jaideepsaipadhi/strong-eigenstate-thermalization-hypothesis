import sys,random,numpy as np,itertools;sys.path.insert(0,'.')
sys.argv=["x","0","0","0"];exec(open("lin_rand.py").read().split("D=int(sys.argv[1])")[0])
exec(open("quad.py").read().split("random.seed")[0].split("from lin import gf2rank")[1])
import os;random.seed(int(os.environ['S']));K=10
for D in [int(x) for x in os.environ['DS'].split(',')]:
  Mx=circuit(D);res=analyse(Mx)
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
  def sig(pairs):
    v=[0]*4
    for (c,comp) in pairs: v[comp]^=1<<(OFF+c)
    return tovec(P(Qc.Bs(v,R=150)))
  S={(c,i):sig([(c,i)]) for c in range(K+1) for i in range(4)}
  beta={}
  for k in range(1,K+1):
    for i in range(4):
      for j in range(4):
        beta[k,i,j]=sig([(0,i),(k,j)])^S[0,i]^S[k,j]
  A,piv=rref(np.array(list(beta.values())+list(S.values())));m=len(piv)
  co=lambda x:x[piv]
  Bk=np.array([[ [co(beta[k,i,j]) for j in range(4)] for i in range(4)] for k in range(1,K+1)])  # K x4x4xm
  from lin import gf2rank
  b0={}
  for i in range(4):
    for j in range(4):
      b0[i,j]=co(sig([(0,i),(0,j)])^S[0,i]^S[0,j]) if i!=j else np.zeros(m,dtype=np.uint8)
  def inspan(Lrows,x):
    if not Lrows: return not x.any()
    return gf2rank(np.array(Lrows+[x],dtype=np.uint8))==gf2rank(np.array(Lrows,dtype=np.uint8))
  def bil(k,a,b):
    out=np.zeros(m,dtype=np.uint8)
    for i in range(4):
      for j in range(4):
        if (a>>i)&1 and (b>>j)&1: out^=(b0[i,j] if k==0 else co(beta[k,i,j]))
    return out
  # width 1: sigma of one-cell string s
  def sig1(a):
    out=np.zeros(m,dtype=np.uint8)
    for i in range(4):
      if (a>>i)&1: out^=co(S[0,i])
    for i in range(4):
      for j in range(i+1,4):
        if (a>>i)&1 and (a>>j)&1: out^=b0[i,j]
    return out
  ok=all(sig1(a).any() for a in range(1,16));Wc=1 if ok else 0
  lower=[co(S[0,i]) for i in range(4)]+[b0[i,j] for i in range(4) for j in range(i+1,4)]
  for w in range(2,K+1):
    if not ok: break
    ok=all(not inspan(lower,bil(w-1,a,b)) for a in range(1,16) for b in range(1,16))
    if ok: Wc=w
    lower=lower+[co(beta[w-1,i,j]) for i in range(4) for j in range(4)]
    lr=gf2rank(np.array(lower,dtype=np.uint8))
  print(f"D{D}: m={m}; top-gap certificate: no Psigma=0 string up to width {Wc}",flush=True)
  continue
  per=[]
  for lam in range(1,1<<m):
    L=np.array([(lam>>t)&1 for t in range(m)],dtype=np.uint8)
    seq=[tuple(((Bk[k]@L)%2).flatten()) for k in range(K)]
    ok=None
    for p in range(1,13):
      for pre in range(0,12):
        if all(seq[k]==seq[k+p] for k in range(pre,K-p)): ok=(p,pre);break
      if ok: break
    if ok: per.append((lam,ok))
  # dimension of span of periodic lambdas
  if per:
    Lm=np.array([[(l>>t)&1 for t in range(m)] for l,_ in per],dtype=np.uint8);from lin import gf2rank;ps=gf2rank(Lm)
  else: ps=0
  print(f"D{D}: span dim of all classes up to gap {K}: m={m}; #eventually periodic lambda={len(per)}; p*={ps}; examples {per[:4]}",flush=True)
