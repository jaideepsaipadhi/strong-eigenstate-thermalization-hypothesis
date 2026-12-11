exec(open('/tmp/cl/certr.py').read())
raw=pickle.load(open('/tmp/cl/best_2_6.pkl','rb'))
lay=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
L=2*(3*600+20);Ui=build(L,2,lay)
for word in ['X','Y','Z']:
  for s0 in (0,1):
    O=stim.PauliString(L);O[L//2+s0]=word;cur=O;a=[0]
    for d in range(1,600):
      cur=Ui(cur);a.append(0 if O.commutes(cur) else 1)
    a=np.array(a)
    res={p:int(a[p::p].sum()) for p in (1,2,4,8,16,32,64,128)}
    print(word,s0,'#anticommuting lags among multiples of p (d<600):',res)
