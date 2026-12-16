import sys,random,numpy as np,itertools;sys.path.insert(0,'.')
sys.argv=["x","0","0","0"];exec(open("lin_rand.py").read().split("D=int(sys.argv[1])")[0])
exec(open("quad.py").read().split("random.seed")[0].split("from lin import gf2rank")[1])
import os;random.seed(int(os.environ.get('S','7')));K=40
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
  for i in range(4):
    for j in range(4):
      beta[0,i,j]=(sig([(0,i),(0,j)])^S[0,i]^S[0,j]) if i!=j else np.zeros_like(S[0,0])
  A,piv=rref(np.array(list(beta.values())+list(S.values())));m=len(piv)
  co=lambda x:x[piv]
  Bk=np.array([[ [co(beta[k,i,j]) for j in range(4)] for i in range(4)] for k in range(1,K+1)])  # K x4x4xm
  from lin import gf2rank
  best=(0,None)
  for Lp in range(1,13):
    rows=[]
    for k in range(10,K-Lp):
      for i in range(4):
        for j in range(4): rows.append(Bk[k+Lp,i,j]^Bk[k,i,j])
    d=m-gf2rank(np.array(rows,dtype=np.uint8))
    if d>best[0]: best=(d,Lp)
  from lin import nullspace
  Lp=best[1]
  if Lp:
    rows=[Bk[k+Lp,i,j]^Bk[k,i,j] for k in range(10,K-Lp) for i in range(4) for j in range(4)]
    for lam in nullspace(np.array(rows,dtype=np.uint8)):
      seq=[int(((Bk[k].reshape(16,m)@lam)%2).any()) for k in range(K)]
      wt=[int(((Bk[k].reshape(16,m)@lam)%2).sum()) for k in range(K)]
      b0=np.array([[co(beta[0,i,j]) for j in range(4)] for i in range(4)]).reshape(16,m)
      v0=(b0@lam)%2
      per=next(P for P in range(1,13) if all(np.array_equal((Bk[k].reshape(16,m)@lam)%2,(Bk[k+P].reshape(16,m)@lam)%2) for k in range(0,K-P)))
      wrap=np.array_equal(v0,(Bk[per-1].reshape(16,m)@lam)%2)
      sym=np.array_equal((Bk[per-2].reshape(16,m)@lam)%2 if per>1 else v0, ((Bk[0].reshape(4,4,m)).transpose(1,0,2).reshape(16,m)@lam)%2)
      print(f"   period {per}: lambda.beta_0 weight {int(v0.sum())}; wrap-around beta_P==beta_0: {wrap}; reflection beta_(P-1)==beta_1^T: {sym}")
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
