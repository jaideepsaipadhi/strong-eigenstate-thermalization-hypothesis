import sys;sys.path.insert(0,'.')
exec(open('degen.py').read().split("res=defaultdict(Counter)")[0])
res=defaultdict(Counter)
for line in open('gates.txt'):
  tok=line.split();cnt=int(tok[1])
  M=[[Z]*4 for _ in range(4)]
  for t in tok[2:]:
    a,c,es=t.split(':');M[int(a)][int(c)]=frozenset(int(e) for e in es.split(',') if e)
  chi=charpoly(M)
  sp=max(max(v)-min(v) for k,v in chi.items() if v)   # max degree spread of coefficients
  refl=all(frozenset(-e for e in v)==v for v in chi.values())
  cls='all15' if cnt==15 else ('0-2' if cnt<=2 else 'mid')
  res[cls][('R' if refl else 'n')+str(sp)]+=1
for k in ('all15','mid','0-2'): print(k,sorted(res[k].items()))
