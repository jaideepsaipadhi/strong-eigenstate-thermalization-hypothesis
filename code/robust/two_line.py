import gen_t as G, itertools, sys
from adaptive_prover import prove
t=frozenset(eval(sys.argv[1])); gam=sorted(eval(sys.argv[2])); C=G.Circuit(t)
lines=[(1,1),(1,3),(2,2),(2,6),(1,0),(2,1),(3,3),(1,2),(3,1),(2,3),(3,5),(5,7)]
for s1,s2 in [(1,1),(2,2),(1,2),(2,1),(3,3),(2,3),(3,2),(4,4)]:
    for u,v in itertools.permutations(lines,2):
        ok,_=prove(C,gam,[u,v],[s1,s2],cap=3000)
        if ok: print("FOUND",u,v,(s1,s2),flush=True); sys.exit()
    print((s1,s2),"none",flush=True)
