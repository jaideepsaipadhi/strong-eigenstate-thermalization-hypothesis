import sys;sys.path.insert(0,'.')
from wincert import *
from collections import Counter,defaultdict
def tdivmod_monic(chi,m,s):
  # divide chi(t) (dict deg->laurent) by t^m + y^s ; return remainder==0
  r={k:v for k,v in chi.items()}
  deg=max(r)
  for d in range(deg,m-1,-1):
    c=r.get(d,Z)
    if not c: continue
    r[d]=Z
    r[d-m]=r.get(d-m,Z)^frozenset(e+s for e in c)
  return all(not v for v in r.values())
res=defaultdict(Counter)
for line in open('gates.txt'):
  tok=line.split();cnt=int(tok[1])
  M=[[Z]*4 for _ in range(4)]
  for t in tok[2:]:
    a,c,es=t.split(':');M[int(a)][int(c)]=frozenset(int(e) for e in es.split(',') if e)
  chi=charpoly(M)
  feat=None
  for m in range(1,13):
    for s in range(-3*m,3*m+1):
      if tdivmod_monic(chi,m,s): feat=(m,s);break
    if feat: break
  cls='all15' if cnt==15 else ('0-2' if cnt<=2 else 'mid')
  res[cls]['monomial-root factor' if feat else 'none']+=1
for k,v in res.items(): print(k,dict(v))
print('--- reflection test: chi(y^-1)==chi(y) ---')
res=defaultdict(Counter)
for line in open('gates.txt'):
  tok=line.split();cnt=int(tok[1])
  M=[[Z]*4 for _ in range(4)]
  for t in tok[2:]:
    a,c,es=t.split(':');M[int(a)][int(c)]=frozenset(int(e) for e in es.split(',') if e)
  chi=charpoly(M)
  refl=all(frozenset(-e for e in v)==v for v in chi.values())
  cls='all15' if cnt==15 else ('0-2' if cnt<=2 else 'mid')
  res[cls]['refl' if refl else 'nonrefl']+=1
for k,v in res.items(): print(k,dict(v))
