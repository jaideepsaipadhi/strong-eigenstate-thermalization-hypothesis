import stim,pickle,random,sys,os
seed=int(sys.argv[1]);random.seed(seed)
import numpy as np
np.random.seed(seed)
lay=[]
for o in (0,1,0,1):
  t=stim.Tableau.random(2)
  xs=[str(t.x_output(k)) for k in range(2)];zs=[str(t.z_output(k)) for k in range(2)]
  lay.append((xs,zs,o))
pickle.dump(lay,open('/tmp/cl/circuits/rand_%d.pkl'%seed,'wb'))
