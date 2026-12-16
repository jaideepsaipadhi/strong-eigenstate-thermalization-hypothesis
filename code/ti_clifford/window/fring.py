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
  from lin import gf2rank
  fpoly=[e for e in sorted(set())]
  # factor f16 exponents
  cp1=charpoly(M1);R1=set()
  for c in cp1: R1^=set(c)
  lo=min(R1);fp=sp.Poly(sum(Y**(e-lo) for e in R1),Y,modulus=2)
  fexp=None
  for h,mu in sp.factor_list(fp.as_expr(),modulus=2)[1]:
    hp=sp.Poly(h,Y,modulus=2)
    if hp.degree()==16: fexp=[16-k for k,c in enumerate(hp.all_coeffs()) if int(c)%2]
  print("f exps",fexp,flush=True)
  def sigp(pairs):
    v=[0]*RR
    for (c,comp) in pairs: v[comp]^=1<<(OFF+c)
    return tovec(P(Qc.Bs(v,R=150)))
  base=[]
  for c in range(0,6):
    for j in range(RR): base.append(sigp([(c,j)]))
  U=[];Vv=list(base)
  for i in range(RR):
    fu=[(e,i) for e in fexp]
    pf=sigp(fu);U.append(pf);Vv.append(pf)
    for j in range(RR):
      for c in range(-3,20):
        x=sigp(fu+[(c,j)])^pf^sigp([(c,j)])
        U.append(x);Vv.append(x)
    print(" i",i,flush=True)
  dV=gf2rank(np.array(Vv,dtype=np.uint8));dU=gf2rank(np.array(U,dtype=np.uint8))
  print(f"dim V={dV}, dim U(f-differences)={dU}, candidate f-ring functionals={dV-dU}",flush=True)
