exec(open('/tmp/cl/hunt2.py').read().split("tag=sys.argv[1]")[0])
import pickle,glob
H=np.array([[1,1],[1,-1]])/np.sqrt(2);S=np.diag([1,1j]);SW=np.eye(4)[[0,2,1,3]];I2=np.eye(2);iSW=SW@np.diag([1,1j,1j,1])
lv=[(stim.Tableau.from_unitary_matrix(np.kron(I2,S@H)@iSW,endian='big'),0),(stim.Tableau.from_unitary_matrix(np.kron(S@H,S@H)@iSW,endian='big'),1)]
raw=pickle.load(open(glob.glob('/tmp/cl/cand_b_4_*.pkl')[0],'rb'))
ln=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
for name,lay in [('VaVb',lv),('4-layer',ln)]:
  Tmax=200;L=2*(3*Tmax+20);Ui=build(L,2,lay);t0=time.time()
  for w in range(1,8):
    worst=0;never=0;n=0
    for _,s0,word,v in WS[w]:
      if time.time()-t0>50: break
      O=stim.PauliString(L)
      for i,c in enumerate(word):
        if c!='I': O[L//2+s0+i]=c
      cur=O;tfirst=None
      for t in range(1,Tmax):
        cur=Ui(cur)
        if not O.commutes(cur): tfirst=t;break
      n+=1
      if tfirst is None: never+=1
      else: worst=max(worst,tfirst)
    print(f'{name} window {w}: {n} Paulis; latest first-anticommutation time = {worst}; never anticommute within {Tmax}: {never}',flush=True)
    if time.time()-t0>50: break
