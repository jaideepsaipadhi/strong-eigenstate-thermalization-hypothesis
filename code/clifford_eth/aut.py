import sys;sys.path.insert(0,'/tmp/th');from fast import *
N=1<<16;P=1024
import pickle
for nm,v0 in [('Z0Z1',(0,B,0,B)),('X0',(B,0,0,0)),('Z0',(0,B,0,0))]:
  a=seq(v0,N)
  # kernel: states = (m,r) with sequence n->a(m n + r)
  states={};order=[];queue=[(1,0)]
  def key(m,r): return a[r::m][:P].tobytes()
  trans={}
  while queue:
    m,r=queue.pop(0);k=key(m,r)
    if k in states: continue
    if len(a[r::m])<P: print('prefix too short',m,r);break
    states[k]=len(order);order.append((m,r));queue+= [(2*m,r),(2*m,r+m)]
  for i,(m,r) in enumerate(order):
    trans[i]=(states[key(2*m,r)],states[key(2*m,r+m)])
  out=[a[r] for m,r in order]
  print(nm,'states',len(order),'trans',trans,'out',out)
  pickle.dump((order,trans,out),open(f'/tmp/th/aut_{nm}.pkl','wb'))
