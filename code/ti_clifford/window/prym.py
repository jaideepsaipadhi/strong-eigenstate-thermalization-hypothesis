import sys,random,numpy as np;sys.path.insert(0,'.')
sys.argv=["x","0","0","0"];exec(open("lin_rand.py").read().split("D=int(sys.argv[1])")[0])
from lin import gf2rank
random.seed(11)
def xor(a,b): return tuple(x^y for x,y in zip(a,b))
for D in (12,16):
  for t in range(4):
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
    vecs=[]
    for k in range(300):   # random strings of width <=3
      w=random.randint(1,3)
      v=[0]*4
      for c in range(w):
        for comp in range(4):
          if random.random()<0.5: v[comp]^=1<<(OFF+c)
      if not any(v): continue
      vecs.append(tovec(P(Qc.Bs(v,R=150))))
    sp=gf2rank(np.array(vecs))
    print(f"depth {D}: dim V_inv={res['dinv']}  span of P sigma(v) over 300 short strings={sp}  (ratio {sp/res['dinv']:.2f})",flush=True)
