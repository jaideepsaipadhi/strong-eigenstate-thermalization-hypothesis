import sys;sys.path.insert(0,'/tmp/th');from fast import *;import pickle
from fractions import Fraction as Fr
for nm,v0 in [('Z0Z1',(0,B,0,B)),('X0',(B,0,0,0)),('Z0',(0,B,0,0))]:
  order,tr,out=pickle.load(open(f'/tmp/th/aut_{nm}.pkl','rb'));Q=len(order)
  a=seq(v0,1<<14)
  def ev(n):
    q=0
    while n: q=tr[q][n&1];n>>=1
    return out[q]
  ok=all(ev(n)==a[n] for n in range(1<<14))
  f0=np.array([1-2*o for o in out],complex)
  def Bm(t):
    M=np.zeros((Q,Q),complex)
    for q in range(Q):
      for b in (0,1): M[q,tr[q][b]]+=np.exp(2j*np.pi*b*t)
    return M
  def F(t,K):
    v=f0.copy()
    for i in reversed(range(K)): v=Bm((2**i*t)%1)@v
    return abs(v[0])/2**K
  print(nm,'automaton reproduces a(n) for n<2^14:',ok)
  print('  eig B(0):',np.round(np.linalg.eigvals(Bm(0)),3))
  for K in (14,15,16):
    print(f'  K={K} mean|θ=0|={F(0,K):.4f}', ' dyadic max:',round(max(F(j/2**k,K) for k in range(1,7) for j in range(1,2**k,2)),4),
          ' odd-den (2^p-1, p<=10) max:',round(max(F(j/(2**p-1),K) for p in range(2,11) for j in range(1,2**p-1)),4))
  # periodic cycles: spectral radius of cycle product vs 2^p
  worst=0
  for p in range(1,13):
    for j in range(1,2**p-1):
      t=j/(2**p-1);C=np.eye(Q)
      for i in range(p): C=C@Bm((2**i*t)%1)
      worst=max(worst,max(abs(np.linalg.eigvals(C)))/2**p)
  print('  max over doubling cycles p<=12 of rho(C)/2^p =',round(worst,4))
