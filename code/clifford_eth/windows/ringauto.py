import sys
exec(open('/tmp/cl/rscan.py').read().split('for k in (4,5,6,7)')[0])
c3={2,1,0,-2};c2={3,-3};c1={2,0,-1,-2}
def mul(a,b):
  r=set()
  for x in a:
    for z in b: r^={x+z}
  return r
def add(*xs):
  r=set()
  for x in xs: r^=set(x)
  return r
def ext(s,n):  # extend recurrent sequence s (list of 4) to length n
  s=[set(x) for x in s]
  while len(s)<n: s.append(add(mul(c3,s[-1]),mul(c2,s[-2]),mul(c1,s[-3]),s[-4]))
  return s
Lam=lambda P:{e//2 for e in P if e%2==0}
def D(state,d):
  s=ext(state,d+7);return tuple(frozenset(Lam(s[d+2*i])) for i in range(4))
def f(state):  # values at y=1 for h=0..3
  s=ext(state,4);return tuple(len(x)%2 for x in s)
def Bs(word,s0):
  v=vec(s0,word);w=v;out=[]
  for n in range(4):
    e=set()
    for j in range(-200,201):
      sv=[(x<<j) if j>=0 else (x>>-j) for x in v]
      if form(sv,w): e.add(j)
    out.append(frozenset(e));w=step(w)
  return tuple(out)
word,s0=sys.argv[1],int(sys.argv[2])
st=Bs(word,s0)
# sanity vs direct ring: value at n on ring 2^a = f(D_digits(st))[n>>a]
s=D(D(st,0),0)   # n ≡ 0 mod 4
# closure: track flag "seen a 1 digit"
from collections import deque
seen={(s,False)};Q=deque([(s,False,2)]);bad=[];zeroonly={}
while Q:
  x,one,depth=Q.popleft()
  fx=f(x)
  if one and any(fx): bad.append((depth,fx))
  if not one: zeroonly.setdefault(depth,fx)
  for d in (0,1):
    y=(D(x,d),one or d==1)
    if y not in seen and len(seen)<200000: seen.add(y);Q.append((y[0],y[1],depth+1))
print(word,s0,'states',len(seen),'| states after a 1-digit with nonzero ring value:',len(bad),bad[:3])
print('  all-zero digits path, f(h=0..3) by a:',sorted(zeroonly.items())[:14])
