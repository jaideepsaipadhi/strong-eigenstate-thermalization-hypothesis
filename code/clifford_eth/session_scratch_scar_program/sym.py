import sympy as sp, itertools, time
t0=time.time()
z=sp.symbols('z'); I=sp.I; r2=sp.sqrt(2); L=9
def conj(e): return sp.expand(sp.conjugate(e).subs(sp.conjugate(z),1/z))
# gates: G = K F, K=(1-iX)/sqrt2, F=diag(1/z, z) (e^{-ih}=1/z)
K=sp.Matrix([[1,-I],[-I,1]])/r2; F=sp.diag(1/z,z); G=K*F
m=sp.Matrix([1,-1])/r2
Fd=sp.diag(z,1/z)
w8=sp.exp(-I*sp.pi/4)
def pairvec():
  a=m; b=Fd*m; v=[]
  for i in range(2):
    for j in range(2):
      zi,zj=1-2*i,1-2*j
      v.append(sp.exp(I*sp.pi/4*zi*zj)*a[i]*b[j])   # D^dag = e^{+i pi/4 ZZ}
  return v
pv=pairvec()
pairs=[(1,2),(3,4),(5,6),(7,8)]
def state(phi):
  vec={}
  for bits in itertools.product((0,1),repeat=L):
    amp=phi[bits[0]]
    for (a,b) in pairs: amp*=pv[2*bits[a]+bits[b]]
    vec[bits]=amp
  return vec
def U(vec):
  out={}
  for bits,amp in vec.items():
    zs=[1-2*x for x in bits]
    ph=sum(zs[j]*zs[(j+1)%L] for j in range(L))
    out[bits]=amp*sp.exp(-I*sp.pi/4*ph)
  for j in range(L):
    new={}
    for bits,amp in out.items():
      for s in (0,1):
        nb=list(bits); nb[j]=s; nb=tuple(nb)
        new[nb]=new.get(nb,0)+G[s,bits[j]]*amp
    out={k:sp.expand(v) for k,v in new.items()}
  return out
T=sp.zeros(2,2)
ref={i:state([1 if k==i else 0 for k in (0,1)]) for i in (0,1)}
for j in (0,1):
  v=U(U(ref[j]))
  for i in (0,1):
    T[i,j]=sp.simplify(sum(conj(ref[i][b])*v[b] for b in v))
print('T1 =',T)
print('T^dag T =',sp.simplify((T.H.subs(sp.conjugate(z),1/z))*T))
print('time',time.time()-t0)
