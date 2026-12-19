import sys;sys.path.insert(0,'.')
exec(open('degen.py').read().split("res=defaultdict(Counter)")[0])
res=defaultdict(Counter)
for line in open('gates.txt'):
  tok=line.split();cnt=int(tok[1])
  M=[[Z]*4 for _ in range(4)]
  for t in tok[2:]:
    a,c,es=t.split(':');M[int(a)][int(c)]=frozenset(int(e) for e in es.split(',') if e)
  chi=charpoly(M)
  refl=all(frozenset(-e for e in v)==v for v in chi.values())
  mono=any(tdivmod_monic(chi,m,s) for m in range(1,13) for s in range(-3*m,3*m+1))
  # reducibility test: does chi factor as product of two monic quadratics in t over F2[y^-k..y^k]? (cheap search skipped) ; record M(1) order
  cls='all15' if cnt==15 else ('0-2' if cnt<=2 else 'mid')
  res[cls][('R' if refl else '-')+('G' if mono else '-')]+=1
for k,v in res.items(): print(k,dict(v))
