import os
os.environ['CIRC']='rand_7'
exec(open('/tmp/cl/r7.py').read().split("K=int(os.environ")[0])
for w,s0 in (('XX',0),('Y',1),('XXY',0)):
  out=[]
  for q in (16,32,64,128,256):
    T,Dd=ringD(w,s0,q)
    ds=[dd for dd in range(1,T+1) if T%dd==0 and not any(Dd[0::dd])]
    out.append((q,T,ds[:4]))
  print(w,s0,'(cells,T,smallest isotropic steps)',out,flush=True)
