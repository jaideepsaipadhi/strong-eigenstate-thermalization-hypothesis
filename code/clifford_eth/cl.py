import sys;sys.path.insert(0,'/tmp/th');from orb import *;import networkx as nx
Va=np.kron(I,S@H)@iSW;Vb=np.kron(S@H,S@H)@iSW
T=64;L=4*T+8
x=np.zeros(L,np.uint8);z=np.zeros(L,np.uint8);z[2*T]=1;z[2*T+1]=1
O=orbit(x,z,Va,Vb,L,T);A=anti(O,L)
G=nx.Graph();G.add_nodes_from(range(T));G.add_edges_from(np.argwhere(np.triu(A,1)).tolist())
cl=max(nx.find_cliques(G),key=len);print('max anticomm clique',len(cl),sorted(cl))
# complement coloring = clique cover upper bound
Gc=nx.complement(G);col=nx.coloring.greedy_color(Gc,strategy='DSATUR');k=max(col.values())+1
print('clique cover (DSATUR)',k)
for c in range(k): print(' ',sorted(v for v in col if col[v]==c))
print('max commuting set',len(max(nx.find_cliques(Gc),key=len)))
