exec(open('/tmp/cl/kern.py').read().split("K,Dc=kernel(MM)")[0]+open('/tmp/cl/kern.py').read().split("for P in K: print('   ',fmt(P))")[1])
import random,collections
print('VaVb:',nontrivial(MM))
random.seed(2);res=collections.Counter();ex=[]
for t in range(40):
  Mo=Mmat(stim.Tableau.random(2),stim.Tableau.random(2));M2=[[frozenset(Mo[r][c]) for c in range(4)] for r in range(4)]
  dK,dt,dn,sm=nontrivial(M2);res[dn>0]+=1
  if len(ex)<8: ex.append((dK,dt,dn,sm))
print('random circuits with nontrivial kernel elements:',dict(res));[print('  ',e) for e in ex]
