import numpy as np
exec(open('decouple.py').read().split("print('kinds'")[0])
# F32 subfield of F1024: elements x with x^32==x
F32=[x for x in range(1024) if gp(x,32)==x]
def trF32(x):  # trace F32->F2: x+x^2+...+x^16
  s=0;y=x
  for _ in range(5): s^=y; y=gm(y,y)
  return s  # should be 0 or 1
def det(A): return gm(A[0][0],A[1][1])^gm(A[0][1],A[1][0])
reps={}
for cp in comp:
  c=cp[0]; key=min((c*2**i)%31 for i in range(5))
  reps.setdefault(key,cp)
tot=1.0
for key,cp in sorted(reps.items()):
  c,z,zm,A,vz,wz,kind,o=cp
  # torus: t = a I + b A with det 1, a,b in F32
  T=[]
  for a in F32:
    for b in F32:
      t=[[a^gm(b,A[0][0]),gm(b,A[0][1])],[gm(b,A[1][0]),a^gm(b,A[1][1])]]
      if det(t)==1: T.append(t)
  vals=[]
  for t in T:
    u=[gm(t[0][0],vz[0])^gm(t[0][1],vz[1]),gm(t[1][0],vz[0])^gm(t[1][1],vz[1])]
    val=gm(wz[0],u[1])^gm(wz[1],u[0])
    vals.append(trF32(val) if key!=0 else val)
  phi=1-2*np.array(vals)
  # torus is cyclic: order elements by powers of a generator to do DFT; simpler: max |sum chi phi| via brute over chars needs cyclic order
  # find generator
  def mm(X,Y): return [[gm(X[i][0],Y[0][j])^gm(X[i][1],Y[1][j]) for j in range(2)] for i in range(2)]
  n=len(T); gen=None
  for g in T:
    X=g;k=1
    while X!=[[1,0],[0,1]]: X=mm(X,g);k+=1
    if k==n: gen=g;break
  if gen is None:
    print('coset',key,kind,'|T|',n,'non-cyclic torus (unipotent centraliser); balance',round(abs(phi.sum())/n,3)); continue
  idx={};X=[[1,0],[0,1]]
  for k in range(n): idx[str(X)]=k; X=mm(X,gen)
  seq=np.zeros(n)
  for t,p in zip(T,phi): seq[idx[str(t)]]=p
  F=np.abs(np.fft.fft(seq))
  print('coset',key,kind,'|T|',n,'max|phihat|',round(F.max(),2),'2sqrt(32)=',round(2*32**.5,2),'ratio',round(F.max()/n,3))
  tot*=F.max()/n
print('product bound on max|F|/|C| :',tot)
