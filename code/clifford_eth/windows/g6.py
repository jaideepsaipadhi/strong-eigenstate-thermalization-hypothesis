exec(open('/tmp/cl/lazy2.py').read())
import pickle,glob,sys,collections
def strings_gap(m,k):
  P={'I':(0,0),'X':(1,0),'Y':(1,1),'Z':(0,1)}
  for s0 in range(m):
    for mid in itertools.product('IXYZ',repeat=max(k-2,0)):
      for a in 'XYZ':
        for b in ('XYZ' if k>1 else ['']):
          word=a+''.join(mid)+b if k>1 else a
          if 'I' not in word: continue
          nc=(s0+k-1)//m+1;v=[[0]*(2*m) for _ in range(nc)]
          for i,p in enumerate(word):
            cell,sub=divmod(s0+i,m);x,z=P[p];v[cell][2*sub]=x;v[cell][2*sub+1]=z
          yield s0,word,v
which=sys.argv[1];kmax=int(sys.argv[2])
if which=='VaVb':
  H=np.array([[1,1],[1,-1]])/np.sqrt(2);S=np.diag([1,1j]);SW=np.eye(4)[[0,2,1,3]];I2=np.eye(2);iSW=SW@np.diag([1,1j,1j,1])
  lay=[(stim.Tableau.from_unitary_matrix(np.kron(I2,S@H)@iSW,endian='big'),0),(stim.Tableau.from_unitary_matrix(np.kron(S@H,S@H)@iSW,endian='big'),1)]
else:
  raw=pickle.load(open(glob.glob('/tmp/cl/cand_b_4_*.pkl')[0],'rb'))
  lay=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
C=Circuit(2,lay);T0=time.time()
for k in range(kmax,kmax+1):
  res=collections.Counter();left=[]
  for s0,w,v in strings_gap(2,k):
    if time.time()-T0>270: res['not reached']+=1;continue
    if any_clique(Lazy(C,v),cmax=32): res['clique']+=1
    elif any_clique(Lazy(C,v),cmax=160): res['ext']+=1
    else: res['none']+=1;left.append((w,s0))
  print(which,'strings with internal identities, window',k,dict(res),'unresolved',left[:6],f'[{time.time()-T0:.0f}s]',flush=True)
