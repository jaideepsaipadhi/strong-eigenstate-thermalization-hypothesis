import sys,itertools;sys.path.insert(0,'.')
exec(open('degen.py').read().split("res=defaultdict(Counter)")[0])
def tdiv(chi,f):  # f monic in t: dict deg->laurent ; return remainder zero
  r=dict(chi);df=max(f)
  for d in range(max(r),df-1,-1):
    c=r.get(d,Z)
    if not c: continue
    for k,fk in f.items(): r[d-df+k]=r.get(d-df+k,Z)^pmul(c,fk)
  return all(not r.get(d,Z) for d in range(df))
def has_quad(chi,deg=3):
  for s in range(-4,5):
    for bits in range(1<<(2*deg+1)):
      a=frozenset(e-deg for e in range(2*deg+1) if bits>>e&1)
      f={2:ONE,1:a,0:frozenset([s])}
      if tdiv(chi,f): return True
  return False
res=defaultdict(Counter)
for line in open('gates.txt'):
  tok=line.split();cnt=int(tok[1])
  M=[[Z]*4 for _ in range(4)]
  for t in tok[2:]:
    a,c,es=t.split(':');M[int(a)][int(c)]=frozenset(int(e) for e in es.split(',') if e)
  chi=charpoly(M)
  refl=all(frozenset(-e for e in v)==v for v in chi.values())
  mono=any(tdivmod_monic(chi,m,s) for m in range(1,9) for s in range(-3*m,3*m+1))
  quad=has_quad(chi)
  cls='all15' if cnt==15 else ('0-2' if cnt<=2 else 'mid')
  res[cls][('R' if refl else '-')+('G' if mono else '-')+('Q' if quad else '-')]+=1
for k,v in res.items(): print(k,dict(v))
