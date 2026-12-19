import gen_t as G, sys
from idem_all import graph, clique
t=frozenset(eval(sys.argv[1])); g=sorted(eval(sys.argv[2])); L=int(sys.argv[3])
C=G.Circuit(t); gr=graph(C,g); print("states",len(gr[1]),flush=True)
print(clique(*gr,L))
