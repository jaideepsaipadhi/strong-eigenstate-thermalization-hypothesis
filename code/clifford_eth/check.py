exec(open('/tmp/cl/mech.py').read().split("import sys;sys.path")[0].replace("print(","(lambda *a,**k:None)("))
import sys;sys.path.insert(0,'/tmp/cl');from drive import *
Va=np.kron(I2,S@H)@iSW;Vb=np.kron(S@H,S@H)@iSW
flag=set((n,s0) for k,s0,n,f in threshold(Mmat(stim.Tableau.from_unitary_matrix(Va,endian='big'),stim.Tableau.from_unitary_matrix(Vb,endian='big')))[1])
M4=mm(mm(M,M),mm(M,M))
agree=tot=0;bad=[]
for k,s0,n,_ in strings(5):
  v=vec(n,s0);g=[];w=v
  for i in range(4):
    g.append(form(v,w));w=mv(M4,w)
  c=np.array([1 if -4*m in g[i] else 0 for (i,m) in W],dtype=np.uint8)
  # also check no coefficient outside window
  outside=any(e%4==0 and abs(e)//4>mmax for gi in g for e in gi)
  pred=not (A.astype(int)@c%2).any()
  tot+=1;agree+=(pred==((n,s0) in flag));
  if pred!=((n,s0) in flag) or outside: bad.append((n,s0,pred,outside))
print(f'flag <=> c(v) in cancellation subspace: agree {agree}/{tot}; issues {bad[:5]}')
