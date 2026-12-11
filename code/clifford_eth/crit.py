exec(open('/tmp/cl/kern.py').read().split("K,Dc=kernel(MM)")[0])
exec(open('/tmp/cl/mech.py').read().split("chi=det_lam()")[0].split("Mo=[[")[1].join(["Mo=[[",""]) if False else "")
src=open('/tmp/cl/mech.py').read();exec(src[src.index("def mv"):src.index("def show")])
exec(src[src.index("P={'X'"):src.index("# char poly")])
from drive import strings,threshold
Dc=Dt_of(MM)
def bivar(Dc): return frozenset((e,j) for j,c in enumerate(Dc) for e in c)
D2=bivar(Dc)
def bm(A,B):
  r=set()
  for a in A:
    for b in B: r^={(a[0]+b[0],a[1]+b[1])}
  return frozenset(r)
def Lam(P): return frozenset((a//2,b//2) for a,b in P if a%2==0 and b%2==0)
FS=None
def ct_zero(P,Nt=200):
  global FS
  if FS is None: FS=[set(x) for x in series_inv(Dc,Nt)]
  f=FS;c=np.zeros(Nt+8,dtype=np.uint8)
  for a,b in P:
    for n in range(Nt):
      if -a in f[n]: c[n+b]^=1
  return not c[:Nt].any()
def Qv(v):
  b=[];w=v
  for n in range(4): b.append(form(v,w));w=mv(M,w)
  Q=set()
  for k in range(4):
    for i in range(k+1):
      for e in pm(Dc[i],b[k-i]): Q^={(e,k)}
  return frozenset(Q)
M=MM
flag=set((n,s0,f) for k,s0,n,f in threshold(Mmat(stim.Tableau.from_unitary_matrix(np.kron(I2,S@H)@iSW,endian='big'),stim.Tableau.from_unitary_matrix(np.kron(S@H,S@H)@iSW,endian='big')))[1])
fl={(n,s0):f for n,s0,f in flag}
agree=tot=0
for k,s0,n,_ in strings(5):
  PP=Qv(vec(n,s0));js=[]
  for j in range(5):
    if ct_zero(PP): js.append(j)
    PP=Lam(bm(PP,D2))
  pred=min(js) if js else None;want=fl.get((n,s0));want=None if want is None else {1:0,2:1,4:2,8:3,16:4}[want]
  tot+=1;agree+=(pred==want)
print(f'Cartier criterion (orbit of U^(2^j) commutes iff Lambda^j(Q_v) in K) vs scanner: agree {agree}/{tot}')
