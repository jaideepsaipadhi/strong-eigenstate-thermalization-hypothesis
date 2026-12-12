exec(open('/tmp/cl/zij.py').read().split("for q in (8,16,32,64):")[0])
import pickle
raw=pickle.load(open('/tmp/cl/circuits/four_layer_window5_circuit.pkl','rb'))
lay4=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
def test(word,q):
  L=2*q;Ui=build(L,2,lay4);O=stim.PauliString(L)
  for i,c in enumerate(word):
    if c!='I': O[i]=c
  orb=[O];c=Ui(O)
  while len(orb)<16*q: orb.append(c);c=Ui(c)
  cr=[0 if O.commutes(o) else 1 for o in orb]   # ring c(n), n< 16q
  Tn=len(orb)
  C=lambda n: cr[n%Tn]
  # N: smallest power of 2 with U^N O = ±O (vector)
  N=1
  while not (orb[N]==O or orb[N]==-O): N*=2
  eps_direct=0 if orb[N]==O else 1
  # formula
  tot=0;d=N//2;m=0
  while d>=1:
    # exponents of (t+t^-1)^m, m = N-2d
    exps={0}
    mm=m;i=0
    while mm:
      if mm&1: exps={e+s*(1<<i) for e in exps for s in (1,-1)} if False else (lambda E,b:{x for x in [e+(1<<b) for e in E]+[e-(1<<b) for e in E]})(exps,i)
      mm>>=1;i+=1
    # multiset parity: (t+t^-1)^m product expands with possible collisions; compute properly as poly
    tot^=sum(C(d+e) for e in exps)&1
    m=N-d; d//=2
  # W=(1+t)^{N-1}x as Pauli: product with signs? compute lambda_1(W) via stim: build P_W from orbit products
  W=stim.PauliString(L)
  for k in range(N):
    if (k & (N-1))==k: W=W*orb[k]   # binom(N-1,k) odd for all k<N
  Wn=W.sign;W=W*(1/ W.sign) if False else W
  UW=Ui(W)
  lam1=0 if UW==W else (1 if UW==-W else None)
  return N,eps_direct,(tot+(lam1 or 0))%2,lam1
for w in ('IXXZXIX','IZIXIZIYXX','IXIYYZY','XYZXY'):
  print(w,[(q,test(w,q)) for q in (8,16,32)],flush=True)
