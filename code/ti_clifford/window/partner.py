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
  nb=len(idx)
  def Dmat(d):
    cols=[]
    for (i,e) in idx:
      st=tuple(frozenset([e]) if k==i else frozenset() for k in range(4))
      cols.append(tovec(Qc.D(st,d)))
    return np.array(cols,dtype=np.uint8).T
  D0m,D1m=Dmat(0),Dmat(1)
  ct=np.zeros(nb,dtype=np.uint8);ct[pos[(0,0)]]=1
  C=ct.reshape(1,nb);r0=1
  for it in range(60):
    C2=np.vstack([C,(C.astype(int)@D0m)%2,(C.astype(int)@D1m)%2]).astype(np.uint8)
    C2,_=rref(C2)
    if len(C2)==r0: break
    C=C2;r0=len(C2)
  # K ∩ image: image vectors x = a @ A  with C x = 0
  KI=nullspace(((C.astype(int)@A.T.astype(int))%2).astype(np.uint8))
  print(f"   dim K∩image = {len(KI)}")
  def solve(Bm,y):
    nn,k=Bm.shape;Mm=np.hstack([Bm,y.reshape(-1,1)]).astype(np.uint8)%2;r=0;pv=[]
    for c in range(k):
      p=[i for i in range(r,nn) if Mm[i,c]]
      if not p: continue
      Mm[[r,p[0]]]=Mm[[p[0],r]]
      for i in range(nn):
        if i!=r and Mm[i,c]: Mm[i]^=Mm[r]
      pv.append(c);r+=1
    ok=not Mm[r:,k].any();z=np.zeros(k,dtype=np.uint8)
    for i,c in enumerate(pv): z[c]=Mm[i,k]
    return z,ok
  def boxmap(f):
    cols=[];good=True
    for j in range(m):
      x=A[j];y=np.zeros(nb,dtype=np.uint8)
      for t in np.nonzero(x)[0]:
        i,e=idx[t];e2=f(e)
        if (i,e2) in pos: y[pos[(i,e2)]]^=1
        else: good=False
      z,ok=solve(A.T,y);good&=ok;cols.append(z)
    return np.array(cols).T.astype(int),good
  Ymat,gy=boxmap(lambda e:e+1);Rmat,gr=boxmap(lambda e:-e)
  print(f"   image invariant under shift: {gy}, under reflection e->-e: {gr}")
  lams=[]
  Lp=best[1]
  if Lp:
    rows=[Bk[k+Lp,i,j]^Bk[k,i,j] for k in range(10,K-Lp) for i in range(4) for j in range(4)]
    for lam in nullspace(np.array(rows,dtype=np.uint8)):
      seq=[int(((Bk[k].reshape(16,m)@lam)%2).any()) for k in range(K)]
      wt=[int(((Bk[k].reshape(16,m)@lam)%2).sum()) for k in range(K)]
      zero_far=all(w==0 for w in wt[12:])
      lams.append(lam.astype(int))
      print(f"   lambda on K∩image basis: {[int((z.astype(int)@lam)%2) for z in KI]}")
      img=(A.T@lam)%2  # not used
      print(f"   lambda: weight of lambda.beta_k for k=1..{K}: {wt}  eventually zero={zero_far}")
  if len(lams)==2:
    l1,l2=lams;orb=[];v=l1.copy()
    for j in range(13): orb.append(v.copy());v=(v@Ymat)%2
    span_rank=lambda X:gf2rank(np.array(X,dtype=np.uint8)%2)
    print(f"   lambda2 in span of shifts of lambda1: {span_rank(orb+[l2])==span_rank(orb)}; dim shift-orbit span {span_rank(orb)}")
    if gr:
      orb2=orb+[(o@Rmat)%2 for o in orb]
      print(f"   lambda2 in span of shifts+reflections of lambda1: {span_rank(orb2+[l2])==span_rank(orb2)}; dim {span_rank(orb2)}")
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
