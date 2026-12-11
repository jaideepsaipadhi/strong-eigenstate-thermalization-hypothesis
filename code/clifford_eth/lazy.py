exec(open('/tmp/cl/certr.py').read())
class Lazy:
  def __init__(s,C,v):
    s.C=C;n=C.n;r=C.r
    vpoly=[{} for _ in range(n)]
    for e,cellv in enumerate(v):
      for j in range(n):
        if cellv[j]: vpoly[j]=padd(vpoly[j],{0:1<<e})
    sw=lambda u:[u[i^1] for i in range(n)]
    s.start=[]
    for e,cellv in enumerate(v):
      if not any(cellv): continue
      w=sw(cellv);P={}
      for i in range(n):
        if not w[i]: continue
        for j in range(n):
          if vpoly[j]: P=padd(P,pmul(C.adj[i][j],vpoly[j]))
      s.start.append((key(P),e))
    s.start=tuple(s.start);s.memo={}
  def step1(s,comp,b):
    P=dict(comp[0]);e=comp[1];r=s.C.r;PQ=pmul(P,s.C.Q);E=r*b+e;eps=E&1
    return (key(lam(PQ,eps,b)),(E-eps)//2)
  def step(s,state,b):
    k=(state,b)
    if k not in s.memo: s.memo[k]=tuple(s.step1(c,b) for c in state)
    return s.memo[k]
  def out(s,state): return sum((dict(c[0]).get(0,0)>>c[1])&1 for c in state)%2
  def run(s,state,bits):
    for b in bits: state=s.step(state,b)
    return state
def cycle_states(Lz,state,word,cap=5000):
  # states visited by repeatedly reading `word` from `state`, until repeat; returns list of distinct states
  seen=[];idx={}
  while state not in idx:
    if len(seen)>cap: return None
    idx[state]=len(seen);seen.append(state);state=Lz.run(state,word)
  return seen
def lazy_clique(Lz,cmax=48,bs=(2,4,8)):
  for b in bs:
    rr=b.bit_length()-1
    Zs=cycle_states(Lz,Lz.start,[0]*rr)
    if Zs is None: continue
    for c in range(1,cmax+1):
      # word for c*(b^k-1) = c*b^k - c ; for k large: LSB-first bits of (2^{rr k} - c) low part then bits of (c-1)
      Lc=c.bit_length();ok=True
      for z in Zs:
        # small k directly
        for k in range(1,Lc//rr+3):
          if Lz.out(Lz.run(z,bits_of(c*(b**k-1))))!=1: ok=False;break
        if not ok: break
        # large k: word = low(rr*k bits of b^k - c) + bits(c-1)  where low = bits of (2^{rr k}-c) : fixed prefix (Lc bits) then ones
        k0=Lc//rr+3;W0=rr*k0;low=bits_of((1<<W0)-c)+[0]*0
        low=[((1<<W0)-c)>>i&1 for i in range(W0)]
        pre=low[:Lc];ones_needed=W0-Lc   # bits beyond Lc are all 1
        hi=bits_of(c-1) if c>1 else []
        st=Lz.run(z,pre);st=Lz.run(st,[1]*ones_needed)
        # pump by rr ones (one more k): states eventually periodic
        cyc=cycle_states(Lz,st,[1]*rr)
        if cyc is None: ok=False;break
        if any(Lz.out(Lz.run(x,hi))!=1 for x in cyc): ok=False;break
      if ok: return (b,c)
  return None
