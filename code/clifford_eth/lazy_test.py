exec(open('/tmp/cl/lazy.py').read())
H=np.array([[1,1],[1,-1]])/np.sqrt(2);S=np.diag([1,1j]);SW=np.eye(4)[[0,2,1,3]];I2=np.eye(2);iSW=SW@np.diag([1,1j,1j,1])
tA=stim.Tableau.from_unitary_matrix(np.kron(I2,S@H)@iSW,endian='big');tB=stim.Tableau.from_unitary_matrix(np.kron(S@H,S@H)@iSW,endian='big')
C=Circuit(2,[(tA,0),(tB,1)]);t0=time.time();res={}
for k in range(1,5):
  n=sum(1 for s0,w,v in strings_cells(2,k) if lazy_clique(Lazy(C,v)));res[k]=n
print('VaVb lazy clique certified counts k=1..4:',res,'(expect 6,18,54,162)',f'[{time.time()-t0:.0f}s]')
raw=pickle.load(open('/tmp/cl/best_2_6.pkl','rb'))
lay=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
C2=Circuit(2,lay);t0=time.time()
for k in range(1,7):
  ok=0;fail=[];tot=0
  for s0,w,v in strings_cells(2,k):
    if time.time()-t0>85: break
    tot+=1
    if lazy_clique(Lazy(C2,v)): ok+=1
    else: fail.append((w,s0))
  print(f'best depth-6 circuit, k={k}: certified cliques {ok}/{tot}  uncertified e.g. {fail[:3]}  [{time.time()-t0:.0f}s]',flush=True)
  if time.time()-t0>85: break
