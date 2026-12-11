import sys;sys.path.insert(0,'/tmp/th')
exec(open('/tmp/th/all.py').read().split("B=1<<OFF")[0])
B=1<<OFF
paulis={'X':(1,0),'Y':(1,1),'Z':(0,1)}
def mk(sp):
  bits=[0,0,0,0]
  for site,P in sp.items():
    cell,sub=divmod(site,2);x,z=paulis[P];sh=OFF+cell
    if x: bits[2*sub]^=1<<sh
    if z: bits[2*sub+1]^=1<<sh
  return tuple(bits)
for name,sp in [('X0',{0:'X'}),('Y1',{1:'Y'}),('Z1',{1:'Z'})]:
  a=seqg(mk(sp),1<<16);res=kernel_aut(a,P=700);r=checks(*res)
  print(name,'states',r[0],'λ2',r[1],'dyadicOK',r[2],'prim',r[4],'h',r[5])
for name,sp in [('X0Y1',{0:'X',1:'Y'}),('Z1X2',{1:'Z',2:'X'})]:
  a=seqg(mk(sp),1<<15).astype(float)
  print(name,'anticomm density by lag mod 4:',[round(a[1:][ (np.arange(1,len(a))%4)==r].mean(),3) for r in range(4)])
  T,O=kernel_aut(a.astype(np.int8));Qn=len(O);Bm=np.zeros((Qn,Qn))
  for q in range(Qn):
    for b in (0,1): Bm[q,T[q,b]]+=1
  print('   eig B(0):',np.round(sorted(np.linalg.eigvals(Bm),key=abs)[::-1],3))
