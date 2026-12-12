import random,itertools
O=420
def mul(a,b):
  r=0
  while b:
    l=b&-b; s=l.bit_length()-1-O
    r^= (a<<s) if s>=0 else (a>>-s); b^=l
  return r
def mm(A,B): return [[mul(A[i][0],B[0][j])^mul(A[i][1],B[1][j]) for j in range(2)] for i in range(2)]
one=1<<O
def P(c): # palindromic poly from coeff list on 0..d: f=sum c_k (y^k+y^-k), c0 const
  r=c[0]<<O
  for k,ck in enumerate(c[1:],1):
    if ck: r|=(1<<(O+k))|(1<<(O-k))
  return r
def rnd():
  M=[[one,0],[0,one]]
  for _ in range(random.randint(2,4)):
    f=P([random.randint(0,1) for _ in range(3)])
    G=[[one,f],[0,one]] if random.random()<.5 else [[one,0],[f,one]]
    M=mm(G,M)
  return M
def crop(x): return x&((1<<(2*O))-1)
def ct(v,w): # omega((v),(w)) constant term, v=(a,b): a(y^-1)*w1 + b(y^-1)*w0
  def rev(p): return int(bin(p)[2:].zfill(2*O+1)[::-1],2)
  x=mul(rev(v[0]),w[1])^mul(rev(v[1]),w[0])
  return (x>>O)&1
TM=0;tested=0
random.seed(1)
for trial in range(600):
  M=rnd(); v=[1<<O, (1<<O)|(1<<(O+1))] if trial%2 else [1<<O,0]
  seq=[];w=v[:]
  ok=True
  for n in range(1,49):
    w=[crop(mul(M[0][0],w[0])^mul(M[0][1],w[1])),crop(mul(M[1][0],w[0])^mul(M[1][1],w[1]))]
    seq.append(ct(v,w))
  c=lambda n:seq[n-1]
  if not any(seq): continue
  tested+=1
  chain=any(all(c(s*k)==0 for k in range(1,48//s+1)) for s in range(1,13))
  if chain: continue
  # clique test: geometric {2^{jL}}, L<=2, size 4 within range? and generic pumps
  TM+=1
  if TM<4: print(''.join(map(str,seq)))
print('nonzero',tested,'no-chain',TM)
