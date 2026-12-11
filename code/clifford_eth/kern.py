exec(open('/tmp/cl/rank.py').read().split("for mmax in")[0])
import random
def Dt_of(MM):
  chi=det_lam2(MM);return [One,chi.get(3,Z),chi.get(2,Z),chi.get(1,Z),One]   # coefficients of t^0..t^4 (Laurent in y)
def series_inv(Dc,Nt):
  f=[One]
  for n in range(1,Nt):
    s=Z
    for j in range(1,5):
      if n-j>=0: s=pa(s,pm(Dc[j],f[n-j]))
    f.append(s)
  return f
def kernel(MM,ay=4,bt=4,Nt=160):
  Dc=Dt_of(MM);f=series_inv(Dc,Nt)
  basis=[(a,b) for b in range(bt+1) for a in range(-ay,ay+1)]
  # CT_y( y^a t^b / D ) = t^b * h_{-a}(t)
  cols=[]
  for a,b in basis:
    col=np.zeros(Nt,dtype=np.uint8)
    for n in range(Nt-b):
      if -a in f[n]: col[n+b]=1
    cols.append(col)
  A=np.array(cols).T%2
  Mx=A.copy();pivc=[];row=0
  for c in range(Mx.shape[1]):
    nz=[i for i in range(row,Mx.shape[0]) if Mx[i,c]]
    if not nz: continue
    Mx[[row,nz[0]]]=Mx[[nz[0],row]]
    for i in range(Mx.shape[0]):
      if i!=row and Mx[i,c]: Mx[i]^=Mx[row]
    pivc.append(c);row+=1
  free=[c for c in range(len(basis)) if c not in pivc];K=[]
  for fc in free:
    x={fc}
    for r_,pc in enumerate(pivc):
      if Mx[r_,fc]: x.add(pc)
    K.append(frozenset(basis[c] for c in x))
  return K,Dc
def trivial_dim(Dc,ay,bt):
  # multiples D*g(y), g Laurent with CT(g)=0, fitting the box: D has t-deg 4, y-range of D
  ymin=min(min(c) for c in Dc if c);ymax=max(max(c) for c in Dc if c)
  return sum(1 for k in range(-ay,ay+1) if k!=0 and k+ymin>=-ay and k+ymax<=ay) if bt>=4 else 0
def fmt(P): return ' + '.join(f"y^{a}t^{b}" for a,b in sorted(P,key=lambda x:(x[1],x[0])))
K,Dc=kernel(MM)
print('VaVb: D~ =',' + '.join(f'({show(Dc[k])})t^{k}' for k in range(5)))
print('dim K (|a|<=4, t-deg<=4):',len(K),' trivial D*g part dim:',trivial_dim(Dc,4,4))
for P in K: print('   ',fmt(P))

def rank_set(polys,basis):
  idx={b:i for i,b in enumerate(basis)}
  M=np.zeros((len(polys),len(basis)),dtype=np.uint8)
  for r_,P in enumerate(polys):
    for m in P: M[r_,idx[m]]=1
  return len(rref(M)[1]) if len(polys) else 0
def nontrivial(MM,ay=4,bt=4):
  K,Dc=kernel(MM,ay,bt);basis=[(a,b) for b in range(bt+1) for a in range(-ay,ay+1)]
  triv=[]
  for k in range(-ay,ay+1):
    if k==0: continue
    for s in range(bt+1):
      P=set()
      for j,c in enumerate(Dc):
        for e in c: P^={(e+k,j+s)}
      if all(-ay<=a<=ay and 0<=b<=bt for a,b in P): triv.append(frozenset(P))
  rt=rank_set(triv,basis);rk=rank_set(K+triv,basis)
  # smallest nontrivial element (min support) among K
  small=sorted([P for P in K if rank_set(triv+[P],basis)>rt],key=len)
  return len(K),rt,rk-rt,(fmt(small[0]) if small else None)
