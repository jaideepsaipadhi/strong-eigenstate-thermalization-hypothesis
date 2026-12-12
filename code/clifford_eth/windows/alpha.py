import os,numpy as np
os.environ['CIRC']=os.environ.get('CIRC','rand_7')
exec(open('/tmp/cl/r7.py').read().split("K=int(os.environ")[0])
from scipy.optimize import milp,LinearConstraint,Bounds
import sys,time
def alpha(T,Dd):
  edges=[(i,j) for i in range(T) for j in range(i+1,T) if Dd[(j-i)%T]]
  A=np.zeros((len(edges),T))
  for k,(i,j) in enumerate(edges): A[k,i]=1;A[k,j]=1
  # symmetry break: vertex 0 in set (vertex transitive)
  lb=np.zeros(T);lb[0]=1
  r=milp(-np.ones(T),constraints=LinearConstraint(A,-np.inf,1),integrality=np.ones(T),bounds=Bounds(lb,np.ones(T)),options={'time_limit':60})
  return int(round(-r.fun)) if r.x is not None else None, r.status
for spec in os.environ['STRS'].split(','):
  w,s0=spec.split(':');s0=int(s0)
  for q in (8,16,32,64):
    T,Dd=ringD(w,s0,q);t=time.time()
    a,st=alpha(T,Dd)
    print(os.environ['CIRC'],w,s0,'q',q,'T',T,'alpha',a,'alpha/T',None if a is None else round(a/T,3),'status',st,f'{time.time()-t:.0f}s',flush=True)
