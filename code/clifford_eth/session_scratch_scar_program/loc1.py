import numpy as np, itertools, sys
from scipy.optimize import minimize
h=float(sys.argv[1])
e=lambda t: np.exp(1j*t); s2=np.sqrt(2)
X=np.array([[0,1],[1,0]],complex);K=(np.eye(2)-1j*X)/s2;F=np.diag([e(-h),e(h)]);G=K@F
E2=(np.eye(4)+1j*np.kron(X,X))/s2; SW=np.eye(4)[[0,2,1,3]]; Mg=SW@E2@np.kron(K@F,K@F)
z=[1,-1]
def Ltens(n):  # n: 2x2 pair amplitudes (D=1). returns dict (a',b') -> 4x4 matrix over (k1,k2)
  Lt={}
  for ap in (0,1):
    for bp in (0,1):
      Mt=np.zeros((4,4),complex)
      for k1 in (0,1):
        for k2 in (0,1):
          for a in (0,1):
            for b in (0,1):
              amp=Mg[2*ap+bp,2*a+b]*e(-np.pi/4*z[k1]*z[a])*e(-np.pi/4*z[k2]*z[ap])*n[a,b]
              Mt[2*k1+k2,2*b+bp]+=amp
      Lt[(ap,bp)]=Mt
  return Lt
def rhs(n): return {(a,b):(G.conj().T@n@G.conj().T.T)[a,b] for a in (0,1) for b in (0,1)}
words=[w for l in range(1,6) for w in itertools.product([(0,0),(0,1),(1,0),(1,1)],repeat=l)]
def mismatch(n):
  Lt=Ltens(n); r=rhs(n); best=None
  lt=np.array([np.trace(np.linalg.multi_dot([Lt[x] for x in w]+[np.eye(4)])) for w in words])
  rt=np.array([np.prod([r[x] for x in w]) for w in words])
  # allow per-length phase lambda'^len: fit lambda' from length-1 words
  lam=np.vdot(rt[:4],lt[:4])/np.vdot(rt[:4],rt[:4])
  lens=np.array([len(w) for w in words])
  return np.sum(np.abs(lt-lam**lens*rt)**2)/np.sum(np.abs(lt)**2+1e-30), lam
m=np.array([1,-1])/s2; Fd=F.conj().T
Dg=np.diag(np.exp(-1j*np.pi/4*np.array([1,-1,-1,1])))
beta=(Dg.conj().T@np.kron(m,Fd@m)).reshape(2,2)
print('dimer-scar pair: mismatch %.2e, lambda %s'%mismatch(beta))
rng=np.random.default_rng(0); r=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)); r/=np.linalg.norm(r)
print('random pair:     mismatch %.2e'%mismatch(r)[0])
sols=[]
for t in range(20):
  res=minimize(lambda x: mismatch((x[:4]+1j*x[4:]).reshape(2,2)/np.linalg.norm(x))[0], rng.normal(size=8),method='BFGS')
  if res.fun<1e-10:
    n=(res.x[:4]+1j*res.x[4:]).reshape(2,2); n/=np.linalg.norm(n)
    sols.append(round(abs(np.vdot(beta.reshape(-1),n.reshape(-1))),6))
print('solutions found (|overlap with dimer pair|):',sorted(set(sols)),' count',len(sols))
