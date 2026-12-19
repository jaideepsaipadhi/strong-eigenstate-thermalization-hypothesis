import sys,random,numpy as np,itertools;sys.path.insert(0,'.')
sys.argv=["x","0","0","0"];exec(open("lin_rand.py").read().split("D=int(sys.argv[1])")[0])
exec(open("quad.py").read().split("random.seed")[0].split("from lin import gf2rank")[1])
import os;K=int(os.environ.get('K','16'));RR=8
exec(open('couple.py').read().split('for Sdesc')[0].replace('exec(src)','exec(src)'),globals())
for D in [0]:
  S0=[[frozenset({0}) if (i,j)==(0,0) else frozenset() for j in range(4)] for i in range(4)];Cc=matmulL(M1,S0)
  Mx=[[M1[i][j] for j in range(4)]+[Cc[i][j] for j in range(4)] for i in range(4)]+[[frozenset()]*4+[Minv_star[i][j] for j in range(4)] for i in range(4)];res=None
  Qc=QCA(Mx);B=60
  idx=[(i,e) for i in range(RR) for e in range(-B,B+1)];pos={p:j for j,p in enumerate(idx)}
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
    v=[0]*RR
    for (c,comp) in pairs: v[comp]^=1<<(OFF+c)
    return tovec(P(Qc.Bs(v,R=150)))
  S={(c,i):sig([(c,i)]) for c in range(K+1) for i in range(RR)}
  beta={}
  for k in range(1,K+1):
    for i in range(RR):
      for j in range(RR):
        beta[k,i,j]=sig([(0,i),(k,j)])^S[0,i]^S[k,j]
  A,piv=rref(np.array(list(beta.values())+list(S.values())));m=len(piv)
  co=lambda x:x[piv]
  Bk=np.array([[ [co(beta[k,i,j]) for j in range(RR)] for i in range(RR)] for k in range(1,K+1)])  # K xxm
  from lin import gf2rank
  best=(0,None)
  for Lp in range(1,13):
    rows=[]
    for k in range(4,K-Lp):
      for i in range(RR):
        for j in range(RR): rows.append(Bk[k+Lp,i,j]^Bk[k,i,j])
    d=m-gf2rank(np.array(rows,dtype=np.uint8))
    if d>best[0]: best=(d,Lp)
  from lin import nullspace
  Lp=best[1]
  if Lp:
    rows=[Bk[k+Lp,i,j]^Bk[k,i,j] for k in range(4,K-Lp) for i in range(RR) for j in range(RR)]
    for lam in nullspace(np.array(rows,dtype=np.uint8)):
      seq=[int(((Bk[k].reshape(RR*RR,m)@lam)%2).any()) for k in range(K)]
      wt=[int(((Bk[k].reshape(RR*RR,m)@lam)%2).sum()) for k in range(K)]
      zero_far=all(w==0 for w in wt[12:])
      img=(A.T@lam)%2  # not used
      print(f"   lambda: weight of lambda.beta_k for k=1..{K}: {wt}  eventually zero={zero_far}")
  print(f"D{D}: m={m} p*={best[0]} (period {best[1]}) m-p*={m-best[0]} dimVinv={res['dinv'] if res else '?'}",flush=True)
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
