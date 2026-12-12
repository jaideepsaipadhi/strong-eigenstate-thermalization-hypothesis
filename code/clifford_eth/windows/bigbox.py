import sys,os,time
sys.argv=['x',os.environ['CIRC'],'1']
exec(open('/tmp/cl/gen_ss.py').read().split('T0=time.time()')[0])
T0=time.time()
B=int(os.environ['BOX'])
idx=[(i,e) for i in range(4) for e in range(-B,B+1)];n=len(idx);pos={p:j for j,p in enumerate(idx)}
def tup(v):
  st=[set() for _ in range(4)];j=0
  while v:
    if v&1: i,e=idx[j];st[i].add(e)
    v>>=1;j+=1
  return tuple(frozenset(x) for x in st)
def tov(t):
  v=0
  for i in range(4):
    for e in t[i]:
      if abs(e)>B: raise KeyError((i,e))
      v|=1<<pos[(i,e)]
  return v
# linear maps as list of images of basis vectors
def img(d): return [tov(D(tup(1<<j),d)) for j in range(n)]
D0=img(0);D1=img(1);print('maps built',n,f'{time.time()-T0:.0f}s',flush=True)
def apply(Mp,v):
  r=0;j=0
  while v:
    if v&1: r^=Mp[j]
    v>>=1;j+=1
  return r
def basis_of(vs):  # reduced row echelon, returns list
  piv={}
  for v in vs:
    while v:
      h=v.bit_length()-1
      if h in piv: v^=piv[h]
      else: piv[h]=v;break
  return list(piv.values())
def kernel_of_functionals(basis,funcs):
  # subspace of span(basis) annihilated by each func (func: v->bit)
  rows=[(sum(f(b)<<i for i,f in enumerate(funcs)),b) for b in basis]
  piv={};ker=[]
  for a,b in rows:
    while a:
      h=a.bit_length()-1
      if h in piv: pa,pb=piv[h];a^=pa;b^=pb
      else: piv[h]=(a,b);break
    if a==0: ker.append(b)
  return ker
ct0=lambda v: (v>>pos[(0,0)])&1
# symmetric subspace
def back(st,m):
  s=[set(x) for x in st]
  for _ in range(m):
    p=set(s[3])
    for k,c in ((3,2),(2,1),(1,0)): p^=mul(coef[k],s[c])
    s=[p]+s
  return s
symrows=[]
for j in range(n):
  st=[set(x) for x in tup(1<<j)];S=ext(st,6);Bk=back(st,5);bits=0;off=0
  for k in range(5):
    Rm=Bk[5-k] if k>0 else S[0];d=Rm^{-x for x in S[k]}
    for x in d: bits|=1<<(off+x+20*B)
    off+=40*B+1
  symrows.append((bits,1<<j))
piv={};SB=[]
for a,b in symrows:
  while a:
    h=a.bit_length()-1
    if h in piv: pa,pb=piv[h];a^=pa;b^=pb
    else: piv[h]=(a,b);break
  if a==0: SB.append(b)
SB=basis_of(SB);print('dim V_sym',len(SB),f'{time.time()-T0:.0f}s',flush=True)
# invariance check of box under D0 on V_sym
for b in SB: apply(D0,b)
# Fitting: images of V_sym under D0^k
cur=SB;dims=[]
for k in range(1,40):
  cur=basis_of([apply(D0,v) for v in cur]);dims.append(len(cur))
  if k>3 and dims[-1]==dims[-2]==dims[-3]: break
print('rank D0^k on V_sym:',dims,f'{time.time()-T0:.0f}s',flush=True)
Vinv=cur
import pickle;pickle.dump({'Vinv':Vinv,'idx':idx,'B':B},open('/tmp/cl/bigbox_%s_%d.pkl'%(os.environ['CIRC'],B),'wb'))
