exec(open('/tmp/th/cert2.py').read())
exec(open('/tmp/th/clqall.py').read().split("P={'X'")[0].split("exec(open('/tmp/th/fix.py')")[0])
def ev_from(T,O,q,bits):
  for b in bits: q=T[q][b]
  return q
def bits_of(n): return [(n>>i)&1 for i in range(n.bit_length())]
src=open('/tmp/th/clqall.py').read();exec(src[src.index('def find_clique'):src.index("P={'X'")])
B=1<<OFF
def exact(v,N):
  bits=[0,0,0,0]
  for cell in (0,1):
    for j in range(4):
      if v[cell][j]: bits[j]^=1<<(OFF+cell)
  vv=tuple(bits);a=[];w=vv
  for d in range(N):
    p=(vv[0]&w[1])^(vv[1]&w[0])^(vv[2]&w[3])^(vv[3]&w[2]);a.append(bin(p).count('1')&1);w=step(w)
  return a
P={'X':(1,0),'Y':(1,1),'Z':(0,1)}
cases=[]
for s in (0,1):
  for p in P: cases.append({s:p})
for s in (0,1):
  for p,q in itertools.product(P,repeat=2): cases.append({s:p,s+1:q})
for s in (0,1):
  for p,q,r in itertools.product(P,repeat=3): cases.append({s:p,s+1:q,s+2:r})
t0=time.time();bad=[];stats={1:0,2:0,3:0};done=0
for sp in cases:
  T,O,v=combined(sp)
  a=exact(v,600)
  def ev(n):
    q=0
    while n: q=T[q][n&1];n>>=1
    return O[q]
  match=all(ev(n)==a[n] for n in range(600))
  f=find_clique(T,O)
  name=''.join(f'{p}{s}' for s,p in sp.items())
  if match and f: stats[len(sp)]+=1
  else: bad.append((name,match,f))
  done+=1
print('certified automaton + clique, by support size:',stats,'of',{1:6,2:18,3:54},' failures:',bad,f'[{time.time()-t0:.0f}s]')
