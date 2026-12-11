exec(open('/tmp/cl/lazy.py').read())
def decompose(f,k0=12):
  w=[bits_of(f(k)) for k in (k0,k0+1,k0+2,k0+3)]
  # find A,B,C with w(k)=A+B*(k-k0)+C... try block lengths
  for lb in range(1,9):
    if len(w[1])-len(w[0])!=lb: continue
    # find split: common prefix length P with w0[:P]==w1[:P], suffix C = w0[P:]
    for P in range(len(w[0])+1):
      A=w[0][:P];C=w[0][P:];B=w[1][P:P+lb]
      if all(wk==A+B*(i)+C for i,wk in enumerate(w)): return A,B,C,k0
  return None
def family_clique(Lz,c,b,kind):
  rr=b.bit_length()-1
  f=(lambda k:c*(b**k-1)) if kind=='geom' else (lambda k:c*((b**k-1)//(b-1)))
  dec=decompose(f)
  if dec is None: return False
  A,B,Cw,k0=dec
  Zs=cycle_states(Lz,Lz.start,[0]*rr)
  if Zs is None: return False
  for z in Zs:
    for k in range(1,k0+1):
      if Lz.out(Lz.run(z,bits_of(f(k))))!=1: return False
    st=Lz.run(z,A);cyc=cycle_states(Lz,st,B)
    if cyc is None: return False
    if any(Lz.out(Lz.run(x,Cw))!=1 for x in cyc): return False
  return True
def any_clique(Lz,cmax=64):
  for kind in ('geom','rep'):
    for b in (2,4,8,16):
      for c in range(1,cmax+1):
        if family_clique(Lz,c,b,kind): return (kind,b,c)
  return None
