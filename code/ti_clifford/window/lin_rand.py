import sys,random;sys.path.insert(0,'.')
from lin import *
random.seed(int(sys.argv[2]))
def om(a,b): return (a[0]&b[2])^(a[2]&b[0])^(a[1]&b[3])^(a[3]&b[1])
def randsp():
  M=[[int(i==j) for j in range(4)] for i in range(4)]
  for _ in range(30):
    h=[random.randint(0,1) for _ in range(4)]
    if not any(h): continue
    for j in range(4):
      col=[M[i][j] for i in range(4)]
      if om(h,col):
        for i in range(4): M[i][j]^=h[i]
  return M
def circuit(D):
  while True:
    layers=[(randsp(),[random.randint(-1,1) for _ in range(2)]) for _ in range(D)]
    if sum(s for _,sh in layers for s in sh)==0: break
  # M as Laurent matrix: apply layers to unit vectors; state: list of 4 dicts exponent->bit
  M=[[set() for _ in range(4)] for _ in range(4)]
  for c in range(4):
    v=[set() for _ in range(4)];v[c].add(0)
    for A,sh in layers:
      w=[set() for _ in range(4)]
      for a in range(4):
        for b in range(4):
          if A[a][b]: w[a]^=v[b]
      for q in range(2):
        for comp in (q,2+q): w[comp]={e+sh[q] for e in w[comp]}
      v=w
    for a in range(4): M[a][c]=v[a]
  return [[frozenset(x) for x in row] for row in M]
D=int(sys.argv[1]);out=[]
for t in range(int(sys.argv[3])):
  M=circuit(D)
  try: r=analyse(M)
  except AssertionError: continue
  if r is None: print('box overflow');continue
  out.append((r['dinv'],r['dKVinv']))
print('depth',D,'(dinv,dK∩Vinv):',sorted(out))
