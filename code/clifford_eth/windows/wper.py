exec(open('/tmp/cl/krylov.py').read().split('def ring_rank')[0])
import pickle
M=pickle.load(open('/tmp/cl/M.pkl','rb'))
P={'I':(0,0),'X':(1,0),'Y':(1,1),'Z':(0,1)}
def chk(word,q):
  mask=(1<<q)-1;rot=lambda x,e: ((x<<(e%q))|(x>>(q-e%q)))&mask if e%q else x
  v=[0]*4
  for i,ch in enumerate(word):
    cell,qq=divmod(i,2);x,z=P[ch]
    if x: v[qq]^=1<<cell
    if z: v[2+qq]^=1<<cell
  w=v
  for _ in range(2*q-4):
    w=[a^b for a,b in zip([ __import__('functools').reduce(lambda a,b:a^b,[rot(w[c],e) for c in range(4) for e in M[r][c]],0) for r in range(4)],w)]
  per2=all(rot(x,2)==x for x in w)
  return per2,[bin(x).count('1') for x in w]
for word in ('XIYXYZZ','IXIYYZY','IZIYYYYX','XZZXZIX'):
  print(word,[chk(word,q) for q in (32,64)])
