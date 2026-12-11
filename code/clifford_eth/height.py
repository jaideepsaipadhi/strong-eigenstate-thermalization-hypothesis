import numpy as np,sys
from math import gcd
exec(open('/tmp/th/cert.py').read().split("print('Q =")[0])
for nm,v in [('Z0Z1',(0,1,0,1)),('X0',(1,0,0,0)),('Z0',(0,1,0,0))]:
  trans,out=automaton(numerator(v));part=minimize(trans,out)
  ids=sorted(set(part.values()));Qn=len(ids)
  T=np.array([[part[trans[q][b]] for b in (0,1)] for q in sorted(trans,key=lambda q:part[q]) if True][:0] or [[0,0]]*Qn)
  for q in trans: T[part[q]]=[part[trans[q][0]],part[trans[q][1]]]
  O=np.zeros(Qn,int)
  for q in trans: O[part[q]]=out[q]
  # column of n: vector over states q of output after reading n (LSB-first) starting at q
  # col(2n+b)[q] = col(n)[T[q,b]] ; col(1)[q] = O[T[q,1]]
  c1=tuple(O[T[:,1]]);cols={c1:0};lst=[c1];i=0
  while i<len(lst):
    c=np.array(lst[i])
    for b in (0,1):
      d=tuple(c[T[:,b]])
      if d not in cols: cols[d]=len(lst);lst.append(d)
    i+=1
  A=len(lst)
  # MSB substitution on letters: zeta(c)=(c∘T[:,0], c∘T[:,1]); build sequence u_n = letter(n) for n in [1,2^K)
  K=18;u=np.zeros(1<<K,int);u[1]=0
  succ=np.array([[cols[tuple(np.array(lst[i])[T[:,b]])] for b in (0,1)] for i in range(A)])
  for n in range(1,1<<(K-1)): u[2*n]=succ[u[n],0];u[2*n+1]=succ[u[n],1]
  g=0
  for c in range(A):
    pos=np.nonzero(u[1:]==c)[0]
    if len(pos)>1:
      for d in np.diff(pos)[:5000]: g=gcd(g,int(d))
  odd=g
  while odd%2==0 and odd>0: odd//=2
  # primitivity check: some power of letter-transition matrix positive
  Mt=np.zeros((A,A),int)
  for i in range(A):
    for b in (0,1): Mt[i,succ[i,b]]+=1
  P=np.linalg.matrix_power((Mt>0).astype(int),A*A)>0
  print(nm,'MSB alphabet size (exact):',A,' gcd of return gaps:',g,' odd part (height bound):',odd,' primitive:',P.all())
