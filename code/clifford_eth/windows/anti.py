import sys,itertools,time,os
KK=int(os.environ['KK']);circ=os.environ['CIRC']
exec(open('/tmp/cl/w10.py').read().split("T0=time.time();tab=Counter()")[0].replace("KK=int(sys.argv[1]);circ='four_layer_window5_circuit'",""))
q=64;from collections import Counter;tab=Counter()
mask=(1<<q)-1;rot=lambda x,e: ((x<<(e%q))|(x>>(q-e%q)))&mask if e%q else x
def ringvec(w,s0):
  P_={'I':(0,0),'X':(1,0),'Y':(1,1),'Z':(0,1)};v=[0]*4
  for i,ch in enumerate(w):
    cell,qq=divmod(s0+i,2);cell%=q;x,z=P_[ch]
    if x: v[qq]^=1<<cell
    if z: v[2+qq]^=1<<cell
  return v
stp=lambda w:[ __import__('functools').reduce(lambda a,b:a^b,[rot(w[c],e) for c in range(4) for e in M[r_][c]],0) for r_ in range(4)]
fr=lambda a,b:(bin(a[0]&b[2]).count('1')+bin(a[1]&b[3]).count('1')+bin(a[2]&b[0]).count('1')+bin(a[3]&b[1]).count('1'))&1
for k in range(2,KK+1):
 for s0 in (0,1):
  for tt in itertools.product('IXYZ',repeat=k):
    w=''.join(tt)
    if w[0]=='I' or w[-1]=='I': continue
    v=vec(s0,w);x=v;ok=False;cs=[]
    for n in range(1,256): x=step(x);cs.append(form(v,x))
    if not any(not any(cs[p-1::p]) for p in (1,2,4,8,16,32)): continue
    rk=ring_rank(w,s0,q);rv=ringvec(w,s0);xs=[rv]
    for n in range(2*q): xs.append(stp(xs[-1]))
    fixedq = xs[q]==rv
    tab[(('r<=q' if rk<=q else 'r>q'), fixedq, fr(rv,xs[q//2]) if fixedq else None)]+=1
print(circ,'window<=',KK,dict(tab))
