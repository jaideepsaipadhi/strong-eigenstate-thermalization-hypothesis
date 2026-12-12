import pickle,itertools,sys
M=pickle.load(open('/tmp/cl/M.pkl','rb'))
SH=40
def cm(a,b):
  r=0
  while b:
    if b&1: r^=a
    a<<=1;b>>=1
  return r
Mi=[[sum(1<<(e+SH) for e in M[r][c]) for c in range(4)] for r in range(4)]
def mv(w,sh):  # w polys with offset sh -> M w, offset sh+SH
  return [ (lambda r: __import__('functools').reduce(lambda a,b:a^b,[cm(Mi[r][c],w[c]) for c in range(4)],0))(r) for r in range(4)]
def det(m):
  n=len(m)
  if n==1: return m[0][0]
  r=0
  for j in range(n):
    if m[0][j]: r^=cm(m[0][j],det([row[:j]+row[j+1:] for row in m[1:]]))
  return r
P={'I':(0,0),'X':(1,0),'Y':(1,1),'Z':(0,1)}
def vec(s0,w):
  v=[0]*4
  for i,ch in enumerate(w):
    cell,q=divmod(s0+i,2);x,z=P[ch]
    if x: v[q]^=1<<cell
    if z: v[2+q]^=1<<cell
  return v
def kap0(v):
  cols=[v];sh=[0]
  w=v
  for k in range(3):
    w=mv(w,0);cols.append(w)
  # align offsets: column k has offset k*SH; multiply lower ones up
  cols=[[x<<( (3-k)*SH) for x in c] for k,c in enumerate(cols)]
  return det([[cols[c][r] for c in range(4)] for r in range(4)])==0
k=int(sys.argv[1]);hits=[]
for s0 in (0,1):
  for word in itertools.product('IXYZ',repeat=k):
    w=''.join(word)
    if w[0]=='I' or w[-1]=='I': continue
    if kap0(vec(s0,w)): hits.append((w,s0))
print('window',k,'strings with Krylov rank <4:',len(hits),hits[:40])
