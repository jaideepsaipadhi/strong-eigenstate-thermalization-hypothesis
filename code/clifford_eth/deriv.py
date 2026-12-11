exec(open('/tmp/cl/kern.py').read().split("K,Dc=kernel(MM)")[0]+open('/tmp/cl/kern.py').read().split("for P in K: print('   ',fmt(P))")[1])
import random,collections
def bivar(Dc): return frozenset((e,j) for j,c in enumerate(Dc) for e in c)
def bmul(A,B):
  r=set()
  for a in A:
    for b in B: r^={(a[0]+b[0],a[1]+b[1])}
  return frozenset(r)
def ydy(P): return frozenset((a,b) for a,b in P if a%2)   # y d/dy in char 2: keeps odd-y monomials
def lam(P,ry,rt): return frozenset(((a-ry)//2,(b-rt)//2) for a,b in P if a%2==ry and b%2==rt)
def deriv_elems(Dc,ay,bt):
  D=bivar(Dc);out=[]
  for a in range(-2*ay-4,2*ay+5):
    for b in range(0,2*bt+2):
      P=frozenset({(a,b)})
      N=pa(bmul(ydy(P),D),bmul(P,ydy(D)))   # y∂(P/D) numerator over D^2 : yP'D + yPD'
      for rt in (0,1):
        E=lam(N,0,rt)
        if E and all(-ay<=x<=ay and 0<=yv<=bt for x,yv in E): out.append(E)
  return out
DT0=Dt_of
def analyze(Dc,ay=4,bt=4):
  global Dt_of
  Dt_of=lambda MM:Dc
  dK,dt,dn,sm=nontrivial(None,ay,bt)
  K,_=kernel(None,ay,bt);basis=[(a,b) for b in range(bt+1) for a in range(-ay,ay+1)]
  triv=[]
  for k in range(-ay,ay+1):
    if k==0: continue
    for s in range(bt+1):
      P=set()
      for j,c in enumerate(Dc):
        for e in c: P^={(e+k,j+s)}
      if all(-ay<=a<=ay and 0<=b<=bt for a,b in P): triv.append(frozenset(P))
  der=deriv_elems(Dc,ay,bt)
  # check derivative elements really in K
  inK=rank_set(K+der,basis)==rank_set(K,basis)
  span_td=rank_set(triv+der,basis)
  return dict(dimK=dK,triv=dt,nontriv=dn,deriv_inK=inK,triv_plus_deriv=span_td,covers=span_td==dK)
print('VaVb:',analyze(DT0(MM)))
for Dc in ([One,frozenset({-1}),One,frozenset({1}),One],):
  print('1+y^-1t+t^2+yt^3+t^4:',analyze(Dc))
cnt=collections.Counter()
for t in range(30):
  Mo=Mmat(stim.Tableau.random(2),stim.Tableau.random(2));M2=[[frozenset(Mo[r][c]) for c in range(4)] for r in range(4)]
  r=analyze(DT0(M2));cnt[(r['nontriv']>0, r['covers'], r['deriv_inK'])]+=1
print('random: (nontrivial K, triv+deriv covers K, deriv elems in K):',dict(cnt))
