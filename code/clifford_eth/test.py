exec(open('/tmp/cc/bridge.py').read())
H=np.array([[1,1],[1,-1]])/np.sqrt(2);S=np.diag([1,1j]);SW=np.eye(4)[[0,2,1,3]];I2=np.eye(2);iSW=SW@np.diag([1,1j,1j,1])
lv=[(stim.Tableau.from_unitary_matrix(np.kron(I2,S@H)@iSW,endian='big'),0),(stim.Tableau.from_unitary_matrix(np.kron(S@H,S@H)@iSW,endian='big'),1)]
C=Circuit(2,lv)
for s0,w,v in list(strings_cells(2,2))[:4]:
  T1,O1=C.automaton(v);T2,O2,info=c_automaton(C,v)
  print(w,s0,'python minimal',len(O1),'C minimal',len(O2),'|',info)
import pickle
raw=pickle.load(open('/tmp/cl/d6surv.pkl','rb'))
lay=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
C6=Circuit(2,lay);print('depth-6 survivor radius',C6.r)
t0=time.time()
T,O,info=c_automaton(C6,[[1,0,0,0]]);print('X0 automaton: minimal',len(O),'|',info,f'[{time.time()-t0:.1f}s]')
