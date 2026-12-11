exec(open('/tmp/cl/mech.py').read().split("import sys;sys.path")[0].split("for word,s0 in")[0].replace("print(","(lambda *a,**k:None)("))
def frob(p,k): return frozenset(i*k for i in p)
for p in (1,4):
  C={k:frob(chi.get(k,Z),p) for k in range(5)}
  r=[One,Z,Z,Z];hits=collections=None
  ok={'r0==bar r3':True,'r1==bar r2':True}
  for n in range(200):
    if r[0]!=bar(r[3]): ok['r0==bar r3']=False
    if r[1]!=bar(r[2]): ok['r1==bar r2']=False
    if n<6: print(p,n,[show(x) for x in r])
    top=r[3];r=[pm(top,C[0]),pa(r[0],pm(top,C[1])),pa(r[1],pm(top,C[2])),pa(r[2],pm(top,C[3]))]
  print('p',p,ok)
