# Rigorous automaton for a(d) = [y^d z^d] w^T (I - z N(y))^{-1} v over F2, via Cartier operators.
import itertools,pickle,sys
def mul(A,B):
  C=set()
  for (i,j) in A:
    for (k,l) in B: C^={(i+k,j+l)}
  return frozenset(C)
def add(*As):
  C=set()
  for A in As: C^=set(A)
  return frozenset(C)
one=frozenset({(0,0)});y=frozenset({(1,0)});z=frozenset({(0,1)});zero=frozenset()
def P(*mons): return frozenset(mons)
# M entries (row=new component, col=old) from the circuit; N = y*M
# rows x0',z0',x1',z1' ; cols x0,z0,x1,z1
M=[[ 'ym','0','1','1'],
   ['0','ym','1+y','1+y'],
   ['0','0','y','y'],
   ['ym+1','1','1+y','1']]
tr={'0':zero,'1':P((1,0)),'ym':P((0,0)),'y':P((2,0)),'1+y':P((1,0),(2,0)),'ym+1':P((0,0),(1,0))}  # already multiplied by y
N=[[tr[e] for e in row] for row in M]
A=[[add(one if i==j else zero, mul(z,N[i][j])) for j in range(4)] for i in range(4)]  # I - zN (char 2)
def det(Mx):
  n=len(Mx)
  if n==1: return Mx[0][0]
  r=zero
  for j in range(n):
    minor=[row[:j]+row[j+1:] for row in Mx[1:]]
    r=add(r,mul(Mx[0][j],det(minor)))
  return r
Q=det(A)
def adj(Mx):
  n=len(Mx);R=[[None]*n for _ in range(n)]
  for i in range(n):
    for j in range(n):
      minor=[row[:j]+row[j+1:] for k,row in enumerate(Mx) if k!=i]
      R[j][i]=det(minor)
  return R
Ad=adj(A)
def numerator(v):
  # omega(v): pairing u -> sum v_x0 u_z0 + v_z0 u_x0 + v_x1 u_z1 + v_z1 u_x1 ; component order x0,z0,x1,z1
  w=[v[1],v[0],v[3],v[2]]
  num=zero
  for i in range(4):
    for j in range(4):
      if w[i] and v[j]: num=add(num,Ad[i][j])
  return num
def Lam(F,r,s): return frozenset(((i-r)//2,(j-s)//2) for (i,j) in F if i%2==r and j%2==s)
def automaton(Pn):
  states={Pn:0};order=[Pn];trans={}
  k=0
  while k<len(order):
    F=order[k];t=[]
    for b in (0,1):
      G=Lam(mul(F,Q),b,b)
      if G not in states: states[G]=len(order);order.append(G)
      t.append(states[G])
    trans[k]=tuple(t);k+=1
  out=[1 if (0,0) in F else 0 for F in order]
  return trans,out
def minimize(trans,out):
  part={q:out[q] for q in trans}
  while True:
    sig={q:(part[q],part[trans[q][0]],part[trans[q][1]]) for q in trans}
    ids={s:i for i,s in enumerate(sorted(set(sig.values())))}
    new={q:ids[sig[q]] for q in trans}
    if len(set(new.values()))==len(set(part.values())): return new
    part=new
print('Q =',sorted(Q),' Q(0,0)=1:',(0,0) in Q)
for nm,v in [('Z0Z1',(0,1,0,1)),('X0',(1,0,0,0)),('Z0',(0,1,0,0))]:
  Pn=numerator(v);trans,out=automaton(Pn);part=minimize(trans,out)
  # evaluate and compare with fast.py
  sys.path.insert(0,'/tmp/th');from fast import seq,B
  vb=tuple(B if c else 0 for c in v);a=seq(vb,1<<13)
  def ev(n):
    q=0
    while n: q=trans[q][n&1];n>>=1
    return out[q]
  print(nm,'raw states',len(trans),'minimal',len(set(part.values())),'matches a(n), n<2^13:',all(ev(n)==a[n] for n in range(1<<13)))
