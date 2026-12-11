import sympy as sp, itertools, time
t0=time.time()
z=sp.symbols('z'); I=sp.I; r2=sp.sqrt(2); L=9; w=3
K=sp.Matrix([[1,-I],[-I,1]])/r2; F=sp.diag(1/z,z); G=K*F
m=sp.Matrix([1,-1])/r2; Fd=sp.diag(z,1/z)
pv=[sp.exp(I*sp.pi/4*(1-2*i)*(1-2*j))*m[i]*(Fd*m)[j] for i in (0,1) for j in (0,1)]
pairs=[(3,4),(5,6),(7,8)]
ph={}
def state(widx):
  vec={}
  for bits in itertools.product((0,1),repeat=L):
    if bits[:w]!=widx: continue
    amp=sp.Integer(1)
    for (a,b) in pairs: amp*=pv[2*bits[a]+bits[b]]
    vec[bits]=amp
  return vec
def U(vec):
  out={}
  for bits,amp in vec.items():
    zs=[1-2*x for x in bits]; p=sum(zs[j]*zs[(j+1)%L] for j in range(L))
    out[bits]=amp*sp.exp(-I*sp.pi/4*p)
  for j in range(L):
    new={}
    for bits,amp in out.items():
      for s in (0,1):
        nb=list(bits); nb[j]=s; nb=tuple(nb); new[nb]=new.get(nb,0)+G[s,bits[j]]*amp
    out={k:sp.expand(v) for k,v in new.items() if v!=0}
  return out
basis=list(itertools.product((0,1),repeat=w))
refs={b:state(b) for b in basis}
cj=lambda e: sp.conjugate(e).subs(sp.conjugate(z),1/z)
T=sp.zeros(8,8)
for jj,b in enumerate(basis):
  v=U(U(refs[b]))
  for ii,a in enumerate(basis):
    T[ii,jj]=sp.simplify(sum(cj(refs[a][k])*v.get(k,0) for k in refs[a]))
  print('col',jj,round(time.time()-t0),flush=True)
D=sp.simplify(T*T+sp.Rational(1,2)*I*T)
print('T^2 + (i/2) T == 0 :', D==sp.zeros(8,8))
print('rank T:', T.subs(z,sp.Rational(3,5)+sp.Rational(4,5)*I).rank())
print('distinct entries sample:', set(T[:2,:2]))
