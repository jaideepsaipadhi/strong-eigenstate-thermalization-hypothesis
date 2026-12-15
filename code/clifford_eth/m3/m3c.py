import random,numpy as np,sys
sys.path.insert(0,'/tmp/tm2')
exec(open('/tmp/tm2/tmth.py').read().split('t=lambda')[0])
m=3
def cmul(a,b,q):
  r=0;msk=(1<<q)-1
  while b:
    l=b&-b; s=l.bit_length()-1; r^=((a<<s)|(a>>(q-s)))&msk; b^=l
  return r
def rev(a,q):
  r=0
  for i in range(q):
    if a>>i&1: r|=1<<((-i)%q)
  return r
def mono(e,q): return 1<<(e%q)
# layers as functions on state (list of 2m ring polys: X0..X2,Z0..Z2)
def layer_local(state,S,q):  # S: 6x6 F2 symplectic matrix acting per cell
  return [ (lambda i: __import__('functools').reduce(lambda acc,j: acc^ (state[j] if S[i][j] else 0), range(6),0))(i) for i in range(6)]
def layer_shear(state,F,q):  # Z += F(y) X, F symmetric with palindromic entries: F[i][j] list of exponents
  X=state[:3]; Z=state[3:]
  Zn=[Z[i]^__import__('functools').reduce(lambda a,j: a^cmul(sum(mono(e,q) for e in F[i][j]) if F[i][j] else 0, X[j],q) if F[i][j] else a,range(3),0) for i in range(3)]
  return X+Zn
def omega(u,w,q):
  s=0
  for i in range(3):
    s^=cmul(rev(u[i],q),w[3+i],q)^cmul(rev(u[3+i],q),w[i],q)
  return s&1
def rand_sp6(rng):
  # product of random transvections T_v(x) = x + omega(x,v) v on F2^6
  M=[[int(i==j) for j in range(6)] for i in range(6)]
  for _ in range(12):
    v=[rng.randint(0,1) for _ in range(6)]
    def om(a,b): return sum(a[i]*b[3+i]+a[3+i]*b[i] for i in range(3))%2
    T=[[ (int(i==j) + om([int(k==j) for k in range(6)],v)*v[i])%2 for j in range(6)] for i in range(6)]
    M=[[sum(T[i][k]*M[k][j] for k in range(6))%2 for j in range(6)] for i in range(6)]
  return M
def rand_F(rng):
  F=[[[] for _ in range(3)] for _ in range(3)]
  for i in range(3):
    for j in range(i,3):
      exps=[]
      for e in (1,2,3):
        if rng.random()<.5: exps+=[e,-e]
      if i==j and rng.random()<.5: exps+=[0]
      if i!=j and rng.random()<.5: exps+=[0]
      F[i][j]=exps; F[j][i]=[-e for e in exps] if i!=j else exps
  return F
def run(seed,q,string,maxn=20000):
  rng=random.Random(seed)
  layers=[]
  for _ in range(3): layers+=[('L',rand_sp6(rng)),('F',rand_F(rng)),('T',rng.randrange(3))]
  def step(st):
    for kind,obj in layers:
      if kind=='L': st=layer_local(st,obj,q)
      elif kind=='F': st=layer_shear(st,obj,q)
      else:
        st=st[:]; i=obj; st[i]=((st[i]<<1)|(st[i]>>(q-1)))&((1<<q)-1); st[3+i]=((st[3+i]<<1)|(st[3+i]>>(q-1)))&((1<<q)-1)
    return st
  v=[string[i]%((1<<q)) for i in range(6)]
  w=v[:]; seq=[0]
  for n in range(1,maxn):
    w=step(w)
    if w==v: break
    seq.append(omega(v,w,q))
  return seq
if __name__=='__main__':
  for seed in range(200,210):
    for sv in ([1,0,0,0,0,0],[1,0,0,1,0,0],[1,1,0,0,0,1]):
      out=[]
      for q in (16,32,64):
        s=run(seed,q,sv)
        P=len(s)
        if not any(s): out.append((q,P,'c=0')); continue
        out.append((q,P,round(theta(s)/P,3) if P<=1600 else ('big P=%d'%P)))
      print(seed,sv,out,flush=True)
