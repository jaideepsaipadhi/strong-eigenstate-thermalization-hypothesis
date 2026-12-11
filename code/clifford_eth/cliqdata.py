exec(open('/tmp/cl/certr.py').read())
import networkx as nx
raw=pickle.load(open('/tmp/cl/best_2_6.pkl','rb'))
lay=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
Tn=300;L=2*(3*Tn+20);Ui=build(L,2,lay)
O=stim.PauliString(L);O[L//2]='X';orb=[O];cur=O
for d in range(1,Tn): cur=Ui(cur);orb.append(cur)
for T in (32,64,128,256):
  G=nx.Graph();G.add_nodes_from(range(T))
  for i in range(T):
    for j in range(i+1,T):
      if not orb[i].commutes(orb[j]): G.add_edge(i,j)
  # greedy + a few random restarts for large clique
  best=0
  import random
  for rep in range(30):
    order=list(range(T));random.shuffle(order);cl=[]
    for x in order:
      if all(G.has_edge(x,y) for y in cl): cl.append(x)
    best=max(best,len(cl))
  print(f'depth-6 circuit, X0: T={T} greedy max anticommuting clique ~{best}',flush=True)
