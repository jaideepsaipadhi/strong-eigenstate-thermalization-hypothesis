import numpy as np,sys
exec(open('/tmp/th/cert.py').read().split("print('Q =")[0])
K=20
for nm,v in [('Z0Z1',(0,1,0,1)),('X0',(1,0,0,0)),('Z0',(0,1,0,0))]:
  trans,out=automaton(numerator(v));Qn=len(trans);T=np.array([trans[q] for q in range(Qn)]);O=np.array(out)
  R=O[:,None].copy()
  for k in range(K):
    nR=np.empty((Qn,2*R.shape[1]),dtype=R.dtype);nR[:,0::2]=R[T[:,0]];nR[:,1::2]=R[T[:,1]];nR[:,0]=O;R=nR
  a=R[0]
  # MSB-first classes: prefix n (n>=1) -> signature over suffixes of length<=7
  sigs={}
  for n in range(1,1<<10):
    s=tuple(int(a[(n<<k)+w]) for k in range(8) for w in range(1<<k))
    sigs.setdefault(s,n)
  # odd-residue means at N=2^20 for odd m<=31
  s=1-2*a[:1<<20].astype(float);mu=s.mean();dev=0;arg=None
  for m in range(3,32,2):
    for r in range(m):
      d=abs(s[r::m].mean()-mu)
      if d>dev: dev,arg=d,(m,r)
  print(nm,'MSB-first states (sig-based, >=):',len(sigs),' max |mean along r mod m - mean|, odd m<=31:',round(dev,4),arg)
