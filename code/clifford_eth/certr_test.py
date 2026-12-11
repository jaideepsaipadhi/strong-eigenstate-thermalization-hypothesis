exec(open('/tmp/cl/certr.py').read())
H=np.array([[1,1],[1,-1]])/np.sqrt(2);S=np.diag([1,1j]);SW=np.eye(4)[[0,2,1,3]];I2=np.eye(2);iSW=SW@np.diag([1,1j,1j,1])
tA=stim.Tableau.from_unitary_matrix(np.kron(I2,S@H)@iSW,endian='big');tB=stim.Tableau.from_unitary_matrix(np.kron(S@H,S@H)@iSW,endian='big')
C=Circuit(2,[(tA,0),(tB,1)]);print('VaVb radius',C.r)
t0=time.time();summ={}
for k in range(1,6):
  ob=0;cl=0;neither=0
  for s0,word,v in strings_cells(2,k):
    T,O=C.automaton(v);o=obstruction(T,O)
    if o: ob+=1
    elif clique(T,O): cl+=1
    else: neither+=1
  summ[k]=(cl,ob,neither)
print('VaVb, by support size k: (clique, certified obstruction, neither):',summ,f'[{time.time()-t0:.0f}s]')
