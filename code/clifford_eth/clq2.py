import sys,itertools,time;sys.path.insert(0,'/tmp/th')
exec(open('/tmp/th/fix.py').read().split("for name,sp in [('X0',")[0])
def ev_from(T,O,q,bits):
  for b in bits: q=T[q][b]
  return q
def bits_of(n): return [(n>>i)&1 for i in range(n.bit_length())]
def find_clique(T,O):
  Qn=len(O)
  for b in (2,4,8,16):
    r=b.bit_length()-1
    # states reachable from start by 0^{r i}
    Z=[0];q=0
    while True:
      q=ev_from(T,O,q,[0]*r)
      if q in Z: break
      Z.append(q)
    for c in range(1,65):
      Lc=c.bit_length();ok=True
      for k in range(1,Lc+2*Qn+4):
        w=bits_of(c*(b**k-1))
        for z in Z:
          if O[ev_from(T,O,z,w)]!=1: ok=False;break
        if not ok: break
      if ok: return b,c
  return None
P={'X':(1,0),'Y':(1,1),'Z':(0,1)}
def mk2(sp):
  bits=[0,0,0,0]
  for site,Pn in sp.items():
    cell,sub=divmod(site,2);x,z=P[Pn];sh=OFF+cell
    if x: bits[2*sub]^=1<<sh
    if z: bits[2*sub+1]^=1<<sh
  return tuple(bits)
cases=[]
for s in (0,1):
  for p in P: cases.append(({s:p}))
for s in (0,1):
  for p,q in itertools.product(P,repeat=2): cases.append({s:p,s+1:q})
for s in (0,1):
  for p,q,r in itertools.product(P,repeat=3): cases.append({s:p,s+1:q,s+2:r})
t0=time.time();summary={1:[0,0],2:[0,0],3:[0,0]};nocl=[]
for sp in cases:
  if time.time()-t0>105: break
  if len(sp)==1 or (len(sp)==2 and cases.index(sp)<6+13): continue
  a=seqg(mk2(sp),1<<14);res=kernel_aut(a,P=250)
  name=''.join(f'{p}{s}' for s,p in sp.items())
  if res is None: nocl.append(name+'(kernel?)');continue
  T,O=res;f=find_clique(T,O);k=len(sp);summary[k][0]+=1
  if f: summary[k][1]+=1
  else: nocl.append(name)
print('by support size: [tested, clique found]:',summary);print('no clique:',nocl,f'[{time.time()-t0:.0f}s]')
