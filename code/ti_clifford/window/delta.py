import sys,random,numpy as np,itertools;sys.path.insert(0,'.')
sys.argv=["x","0","0","0"];exec(open("lin_rand.py").read().split("D=int(sys.argv[1])")[0])
exec(open("quad.py").read().split("random.seed")[0].split("from lin import gf2rank")[1])
from lin import gf2rank
random.seed(5)
import os;W=int(os.environ["W"])
for D in (12,12):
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
  exec(open('minp.py').read().split('def solve')[1].split('random.seed')[0].replace('(Bm,y):','def solve(Bm,y):',1) if False else '',globals())
  def fromvec(v):
    st=[set() for _ in range(4)]
    for j in np.nonzero(v)[0]:
      i,e=idx[j];st[i]^={e}
    return tuple(frozenset(x) for x in st)
  Bimg=A.T  # columns = image basis (rref rows), n_box x m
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
  cols=[];allok=True
  for j in range(m):
    y=tovec(Qc.D(fromvec(Bimg[:,j]),0));z,ok=solve(Bimg,y);allok&=ok;cols.append(z)
  Ad=np.array(cols).T.astype(int)  # D0 on image, in rref-row coords
  I=np.eye(m,dtype=int);Pw=I.copy()
  for _ in range(m): Pw=(Pw@((Ad+I)%2))%2
  # field part F = image of (A+1)^m ; U = ker
  dF=gf2rank(Pw.astype(np.uint8))
  # coordinates: image vector x (in rref coords a = x[piv]); lambda acts on coords in pivot basis. F basis = columns of Pw (in rref-row coords; rref-row coords = pivot coords since rref)
  Fb=Pw.T.astype(np.uint8)
  # descent on string classes: is D0 Psigma(e_i) a string class of half width?
  vals={}
  for bits in range(1,1<<8):
    vals.setdefault(co(sig(bits)).tobytes(),[]).append(bits)
  vals.setdefault(np.zeros(m,dtype=np.uint8).tobytes(),[]).append(0)
  hits=0;rep=[]
  for i in range(n):
    a=co(S1[i]).astype(int);b=((Ad@a)%2).astype(np.uint8)
    h=vals.get(b.tobytes());hits+=h is not None;rep.append(len(h) if h else 0)
  # pairs: is D0 sigma(e_i+e_j) hit and consistent with linear delta?
  print(f"  W={W}: singles whose D0-image is a width<=2 class: {hits}/{n}; multiplicities {rep}",flush=True)
  continue
  rmin=n;worst=0;low=[]
  for lam in range(1,1<<m):
    L=np.array([(lam>>t)&1 for t in range(m)],dtype=np.uint8)
    Mt=(np.tensordot(L,T,1)%2).astype(np.uint8)
    r=gf2rank(Mt)
    if r<=n-3 and not ((L.astype(int)@((Ad+I)%2))%2).any():
      dep=None;Lk=L.astype(int)
      for k in range(0,m+1):
        if not Lk.any(): dep=k;break
        Lk=(Lk@((Ad+I)%2))%2
      # radical of lambda.B
      from lin import nullspace
      rad=nullspace(Mt)
      # translation test: shift strings by one cell (bits b -> b+4) when it fits
      sh=[]
      for v in rad:
        if v[n-4:].any(): continue
        w=np.zeros(n,dtype=np.uint8);w[4:]=v[:n-4];sh.append(int(gf2rank(np.vstack([rad,w]))==len(rad)))
      low.append(dict(rank=r,Ustar=int(not ((Fb.astype(int)@L)%2).any()),D0invariant=int(not ((L.astype(int)@((Ad+I)%2))%2).any()),nilpotent_depth=dep,radical_dim=len(rad),shift_closed=f"{sum(sh)}/{len(sh)}"))
    if r<rmin: rmin=r;worst=lam
  print(f"D{D}: image D0-invariant={allok}; dim field part in image={dF} of m={m}; \n   {low}",flush=True)
  print(f"D{D} W={W}: n={n} image dim m={m} (dimVinv {res['dinv']})  min rank of lambda.B = {rmin}  -> chain count bound 2^{n-m}+2^{n-rmin/2:.0f}",flush=True)
