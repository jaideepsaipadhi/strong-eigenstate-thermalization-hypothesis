import sys;sys.path.insert(0,'/tmp/cl');from drive import *
import random,pickle
random.seed(0);cnt=collections.Counter();keep=[];t0=time.time()
while time.time()-t0<100:
  tA=stim.Tableau.random(2);tB=stim.Tableau.random(2)
  M=Mmat(tA,tB);k,bad=threshold(M);cnt[k if k else '>5']+=1
  if not k: keep.append((tA,tB,M))
print('threshold k* distribution over random Clifford brickwork pairs:',dict(sorted(cnt.items(),key=lambda x:str(x[0]))),'total',sum(cnt.values()))
pickle.dump([(str(a),str(b),M) for a,b,M in keep],open('/tmp/cl/keep.pkl','wb'))
print('kept (no obstruction up to k=5):',len(keep))
