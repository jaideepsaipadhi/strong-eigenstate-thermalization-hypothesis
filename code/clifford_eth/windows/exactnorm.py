import sys,os,numpy as np,pickle,stim
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh
exec(open('/tmp/cl/zij.py').read().split("def ring_value_word")[0])
circ=sys.argv[1]
raw=pickle.load(open('/tmp/cl/circuits/%s.pkl'%circ,'rb'))
lay=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
def norm(word,s0,q):
  L=2*q;Ui=build(L,2,lay);O=stim.PauliString(L)
  for i,c in enumerate('I'*s0+word):
    if c!='I': O[i%L]=c
  orb=[O];c=Ui(O)
  while c!=O and c!=-O and len(orb)<10000: orb.append(c);c=Ui(c)
  if c==-O: return 0.0
  T=len(orb);dim=1<<L;idx=np.arange(dim)
  rows=[];cols=[];vals=[]
  for P in orb:
    xs,zs=P.to_numpy();xm=sum(int(b)<<i for i,b in enumerate(xs));zm=sum(int(b)<<i for i,b in enumerate(zs))
    # P = sign * prod_i (X^x Z^z with Y = iXZ convention): stim: Y = i X Z ; phase i^{#Y}
    ny=bin(xm&zm).count('1')
    ph=complex(P.sign)*(1j**ny)
    zpar=np.array([bin(int(b)&zm).count('1')&1 for b in idx]) if L<=12 else None
    zp=np.bitwise_count(idx&zm)&1 if hasattr(np,'bitwise_count') else zpar
    rows.append(idx^xm);cols.append(idx);vals.append(ph*(1-2*zp.astype(np.int64)))   # Z^z first then X^x
  A=csr_matrix((np.concatenate(vals)/T,(np.concatenate(rows),np.concatenate(cols))),shape=(dim,dim))
  A=(A+A.getH())/2
  ev=eigsh(A,k=2,which='LM',return_eigenvectors=False)
  return round(max(abs(ev)),4),T
for w,s0 in [(a.split(':')[0],int(a.split(':')[1])) for a in sys.argv[2:]]:
  print(circ,w,s0,[ (q,norm(w,s0,q)) for q in (4,6,8)],flush=True)
