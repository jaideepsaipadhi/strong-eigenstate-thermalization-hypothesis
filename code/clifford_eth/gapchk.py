exec(open('/tmp/cl/lazy2.py').read())
import pickle,glob
H=np.array([[1,1],[1,-1]])/np.sqrt(2);S=np.diag([1,1j]);SW=np.eye(4)[[0,2,1,3]];I2=np.eye(2);iSW=SW@np.diag([1,1j,1j,1])
lv=[(stim.Tableau.from_unitary_matrix(np.kron(I2,S@H)@iSW,endian='big'),0),(stim.Tableau.from_unitary_matrix(np.kron(S@H,S@H)@iSW,endian='big'),1)]
raw=pickle.load(open(glob.glob('/tmp/cl/cand_b_4_*.pkl')[0],'rb'))
ln=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
P={'I':(0,0),'X':(1,0),'Y':(1,1),'Z':(0,1)}
def vec(w,s0,m=2):
  k=len(w);nc=(s0+k-1)//m+1;v=[[0]*(2*m) for _ in range(nc)]
  for i,p in enumerate(w):
    cell,sub=divmod(s0+i,m);x,z=P[p];v[cell][2*sub]=x;v[cell][2*sub+1]=z
  return v
for name,lay,items in [('VaVb',lv,[('ZIY',0),('XIIZ',0),('YIYZ',0),('YIIX',1),('YZIZ',1)]),('new',ln,[('XIYYZY',1),('YXIYYZ',1),('XXZXIX',1)])]:
  C=Circuit(2,lay);L=2*(2*900+20);Ui=build(L,2,lay)
  for w,s0 in items:
    O=stim.PauliString(L)
    for i,c in enumerate(w):
      if c!='I': O[L//2+s0+i]=c
    cur=O;a=[0]
    for d in range(1,800): cur=Ui(cur);a.append(0 if O.commutes(cur) else 1)
    a=np.array(a);zp=[p for p in range(1,129) if not a[p::p].any()]
    ext=None if zp else any_clique(Lazy(C,vec(w,s0)),cmax=400)
    print(name,w,s0,'commuting U^p orbit p:',zp[:4],'| clique c<=400:',ext,flush=True)
