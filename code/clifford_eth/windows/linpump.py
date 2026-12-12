import os,sys,pickle,time
exec(open('/tmp/cl/bigbox.py').read().split("# symmetric subspace")[0])
dat=pickle.load(open('/tmp/cl/bigbox_%s_%d.pkl'%(os.environ['CIRC'],B),'rb'));Vinv=dat['Vinv'];d=len(Vinv)
P=int(os.environ['PER']);KMAX=int(os.environ.get('KMAX','40'))
T0=time.time()
# matrices as list of column images (D[j] = image of e_j). dual: (f∘D)_j = parity(f & D[j])
par=lambda v: bin(v).count('1')&1
def dual(f,Dm): return sum(par(f&Dm[j])<<j for j in range(n))
def compose(A,Bm):  # (A∘B)[j] = A applied to B[j]
  return [apply(A,Bm[j]) for j in range(n)]
# D1^P by repeated squaring
def mpow(Mm,e):
  R=[1<<j for j in range(n)];Bq=Mm
  while e:
    if e&1: R=compose(Bq,R)
    Bq=compose(Bq,Bq);e>>=1
  return R
DP=mpow(D1,P);print('D1^P built',f'{time.time()-T0:.0f}s',flush=True)
ct0=1<<pos[(0,0)]
def dual_digits(f,nn,nd):
  # functional f∘D_{digits} where digits of nn (LSB first) read first-to-last: x -> D_{d_{nd-1}}...D_{d_0} x
  ds=[(nn>>i)&1 for i in range(nd)]
  for dgt in reversed(ds): f=dual(f,D0 if dgt==0 else D1)
  return f
restrict=lambda f: sum(par(f&b)<<i for i,b in enumerate(Vinv))
out=[]
for k in range(1,KMAX):
  tail=dual_digits(ct0,k-1,P+8)          # CT0 ∘ D_{k-1}
  g=tail;seen={};rows=[]
  while g not in seen:
    seen[g]=1
    full=dual_digits(g,(1<<P)-k,P)        # ∘ D_{2^P-k}
    rows.append(restrict(full))
    g=dual(g,DP)                          # next m: insert one more all-ones block
  out.append(sorted(set(rows)))
  print('k',k,'rows',len(set(rows)),f'{time.time()-T0:.0f}s',flush=True)
physrow=restrict(ct0)   # CT(R_0)
# Q-cycle exclusion: functionals defining Q restricted? store Q-membership via D0 orbit later in C (skip: report non-pumping count)
pickle.dump((d,out,physrow),open('/tmp/cl/linpump_%s.pkl'%os.environ['CIRC'],'wb'))
# linear covering: non-pumped set = {x : for every k, some row r in out[k] has r.x = 0}. If every out[k] has 1 row: W = ∩ ker.
single=all(len(r)==1 for r in out)
print('all single-row:',single)
if single:
  rows=[r[0] for r in out]
  piv={}
  for r in rows:
    v=r
    while v:
      h=v.bit_length()-1
      if h in piv: v^=piv[h]
      else: piv[h]=v;break
  print('rank of pumping functionals on V_inv:',len(piv),'of d =',d,'=> dim W =',d-len(piv),' physical-row in span:',end=' ')
  v=physrow
  for h in sorted(piv,reverse=True):
    if (v>>h)&1: v^=piv[h]
  print(v==0)
