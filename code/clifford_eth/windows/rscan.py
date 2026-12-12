import pickle,itertools,sys
M=pickle.load(open('/tmp/cl/M.pkl','rb'))
OFF=400
P={'I':(0,0),'X':(1,0),'Y':(1,1),'Z':(0,1)}
def vec(s0,w):
  v=[0]*4
  for i,ch in enumerate(w):
    cell,q=divmod(s0+i,2);x,z=P[ch];b=1<<(OFF+cell)
    if x: v[q]^=b
    if z: v[2+q]^=b
  return v
def step(w):
  out=[]
  for r in range(4):
    a=0
    for c in range(4):
      if w[c]:
        for e in M[r][c]: a^=(w[c]<<e) if e>=0 else (w[c]>>-e)
    out.append(a)
  return out
def form(a,b): return (bin(a[0]&b[2]).count('1')+bin(a[1]&b[3]).count('1')+bin(a[2]&b[0]).count('1')+bin(a[3]&b[1]).count('1'))&1
def rigid(v,p):
  w=v
  for k in range(4):
    for j in range(-p*(300//p),301,p):
      sv=[(x<<j) if j>=0 else (x>>-j) for x in v]
      if form(sv,w): return False
    for _ in range(p): w=step(w)
  return True
for k in (4,5,6,7):
  for p in (4,8,16):
    hits=[(w,s0) for s0 in (0,1) for t in itertools.product('IXYZ',repeat=k) for w in [''.join(t)] if w[0]!='I' and w[-1]!='I' and rigid(vec(s0,w),p)]
    print('window',k,'p',p,'rigid strings',len(hits),hits[:12],flush=True)
