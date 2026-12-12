import sys,os,time
exec(open('/tmp/cl/bigbox.py').read().split("# symmetric subspace")[0])
# helper: subspace ops with bit ints in V (n dims)
def rref(vs):
  piv={}
  for v in vs:
    while v:
      h=v.bit_length()-1
      if h in piv: v^=piv[h]
      else: piv[h]=v;break
  return piv
def reduce(piv,v):
  for h in sorted(piv,reverse=True):
    if (v>>h)&1: v^=piv[h]
  return v
def preimage_cap(basis,Mp,target_piv):
  # {x in span(basis): Mp x in span(target)} : solve linear conditions
  rows=[(reduce(target_piv,apply(Mp,b)),b) for b in basis]
  piv={};ker=[]
  for a,b in rows:
    while a:
      h=a.bit_length()-1
      if h in piv: pa,pb=piv[h];a^=pa;b^=pb
      else: piv[h]=(a,b);break
    if a==0: ker.append(b)
  return list(rref(ker).values())
def largest_invariant(basis):
  cur=basis
  while True:
    tp=rref(cur)
    a=preimage_cap(cur,D0,tp);a=preimage_cap(a,D1,tp)
    if len(a)==len(cur): return cur
    cur=a
E0=[1<<j for j in range(n)]
ct0bit=1<<pos[(0,0)]
kerct=[b for b in E0 if not (b&ct0bit)]
Q=largest_invariant(kerct);print('dim Q',len(Q),f'{time.time()-T0:.0f}s',flush=True)
# output functionals phi_h(x)=parity of component h
masks=[sum(1<<pos[(h,e)] for e in range(-B,B+1)) for h in range(4)]
phi=lambda v,h: bin(v&masks[h]).count('1')&1
rows=[(sum(phi(b,h)<<h for h in range(4)),b) for b in Q]
piv={};k0=[]
for a,b in rows:
  while a:
    h=a.bit_length()-1
    if h in piv: pa,pb=piv[h];a^=pa;b^=pb
    else: piv[h]=(a,b);break
  if a==0: k0.append(b)
Nn=largest_invariant(list(rref(k0).values()))
print('dim dead subspace N',len(Nn),'=> dim quotient',len(Q)-len(Nn),f'{time.time()-T0:.0f}s',flush=True)
import pickle;pickle.dump((Q,Nn),open('/tmp/cl/linbe_%s.pkl'%os.environ['CIRC'],'wb'))
