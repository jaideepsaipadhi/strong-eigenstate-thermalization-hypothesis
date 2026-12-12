import pickle,sys
M=pickle.load(open('/tmp/cl/M.pkl','rb'))
P={'I':(0,0),'X':(1,0),'Y':(1,1),'Z':(0,1)}
def run(word,s0,q):
  mask=(1<<q)-1
  rot=lambda x,e: ((x<<(e%q))|(x>>(q-e%q)))&mask if e%q else x
  v=[0]*4
  for i,ch in enumerate(word):
    cell,qq=divmod(s0+i,2);cell%=q;x,z=P[ch]
    if x: v[qq]^=1<<cell
    if z: v[2+qq]^=1<<cell
  orb=[v];w=v
  while True:
    w=[ __import__('functools').reduce(lambda a,b:a^b,[rot(w[c],e) for c in range(4) for e in M[r][c]],0) for r in range(4)]
    if w==v or len(orb)>20000: break
    orb.append(w)
  T=len(orb)
  f=lambda a,b:(bin(a[0]&b[2]).count('1')+bin(a[1]&b[3]).count('1')+bin(a[2]&b[0]).count('1')+bin(a[3]&b[1]).count('1'))&1
  D=[f(v,orb[d]) for d in range(T)]
  # greedy clique in Cay(Z_T, D)
  best=0
  for st in range(1,min(T,60)):
    C=[0]
    for x in range(st,T):
      if all(D[(x-c)%T] for c in C): C.append(x)
    best=max(best,len(C))
  return T,sum(D)/T,best
for word,s0 in (('XXZXIX',1),('XIYYZY',1),('XYZXY',0)):
  for q in (32,64,128,256,512):
    print(word,s0,'cells',q,'(T, density, greedy clique)',run(word,s0,q),flush=True)
