import sys,random,numpy as np,itertools;sys.path.insert(0,'.')
sys.argv=["x","0","0","0"];exec(open("lin_rand.py").read().split("D=int(sys.argv[1])")[0])
exec(open("quad.py").read().split("random.seed")[0].split("from lin import gf2rank")[1])
from lin import gf2rank
import os;random.seed(int(os.environ['S']))
W=int(os.environ.get('W','3'))
for D in [int(x) for x in os.environ['DS'].split(',')]:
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
  n=4*W
  def sig(bits):
    v=[0]*4
    for b in range(n):
      if bits>>b&1: v[b%4]^=1<<(OFF+b//4)
    return tovec(P(Qc.Bs(v,R=150)))
  S1={i:sig(1<<i) for i in range(n)}
  rows=list(S1.values());Bm={}
  for i,j in itertools.combinations(range(n),2):
    s=sig((1<<i)|(1<<j));Bm[i,j]=s^S1[i]^S1[j];rows.append(s)
  A,piv=rref(np.array(rows));m=len(piv)
  co=lambda x:x[piv]
  # B tensor: m x n x n
  T=np.zeros((m,n,n),dtype=np.uint8)
  for (i,j),b in Bm.items(): T[:,i,j]=T[:,j,i]=co(b)
  rmin=n;hist={};tot=2**n
  # true chain count: sigma(v) in pivot coords is quadratic: sig(v)=sum v_i S1_i + sum_{i<j} v_iv_j B_ij
  S1c=np.array([co(S1[i]) for i in range(n)]);N=0
  for bits in range(1,1<<n):
    x=np.array([(bits>>t)&1 for t in range(n)],dtype=np.uint8)
    val=(x@S1c)%2
    for (i,j),b in Bm.items():
      if x[i]&x[j]: val^=co(b)
    if not val.any(): N+=1
  print(f'D{D} W={W}: m={m}; nonzero strings with Psigma=0: {N} of {2**n-1}',flush=True);continue
  for lam in range(1,1<<m):
    L=np.array([(lam>>t)&1 for t in range(m)],dtype=np.uint8)
    Mt=(np.tensordot(L,T,1)%2).astype(np.uint8)
    r=gf2rank(Mt)
    hist[r]=hist.get(r,0)+1;tot+=2**(n-r/2)
    if r<rmin: rmin=r
  print(f"D{D} rank hist {dict(sorted(hist.items()))}  refined bound N<= {tot/2**m:.0f}  true nonzero chains {N} of {2**n-1}",flush=True)
  print(f"D{D} W={W}: n={n} image dim m={m} (dimVinv {res['dinv']})  min rank of lambda.B = {rmin}  -> chain count bound 2^{n-m}+2^{n-rmin/2:.0f}",flush=True)
