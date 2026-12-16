import sys,random,numpy as np,os;sys.path.insert(0,'.')
sys.argv=["x","0","0","0"];exec(open("lin_rand.py").read().split("D=int(sys.argv[1])")[0])
from lin import gf2rank
targets={int(a):[int(x) for x in b.split('.')] for a,b in (t.split(':') for t in os.environ['T'].split(','))}
random.seed(101)
circs={}
for trial in range(max(targets)+1):
  D=random.choice((12,16,20,24));Mx=circuit(D)
  if trial in targets: circs[trial]=(D,Mx)
for trial,fexp in targets.items():
  D,Mx=circs[trial];Qc=QCA(Mx);B=60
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
  def sigp(pairs):
    v=[0]*4
    for (c,comp) in pairs: v[comp]^=1<<(OFF+c)
    return tovec(P(Qc.Bs(v,R=150)))
  base=[sigp([(c,j)]) for c in range(6) for j in range(4)]
  base+= [sigp([(0,i),(k,j)]) for k in range(0,12) for i in range(4) for j in range(4) if (k>0 or i<j)]
  U=[];Vv=list(base)
  for i in range(4):
    fu=[(e,i) for e in fexp];pf=sigp(fu);U.append(pf);Vv.append(pf)
    for j in range(4):
      for c in range(-3,len(fexp)+max(fexp)+3):
        x=sigp(fu+[(c,j)])^pf^sigp([(c,j)]);U.append(x);Vv.append(x)
  dV=gf2rank(np.array(Vv,dtype=np.uint8));dU=gf2rank(np.array(U,dtype=np.uint8))
  print(f"trial {trial} D{D} f exps {fexp}: dim V={dV}, dim U={dU}, f-ring functionals={dV-dU}",flush=True)
