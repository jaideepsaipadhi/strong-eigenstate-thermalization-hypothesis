import gen_t as G, itertools, sys
from adaptive_prover import prove
t=frozenset(eval(sys.argv[1])); gam=sorted(eval(sys.argv[2])); C=G.Circuit(t); D=max(t)
H=[(q,r) for q in range(1,9) for r in range(0,D*q+1)]
for ss in [(2,4),(4,2),(2,6),(6,2),(3,5),(5,3),(2,2,4),(4,4,2),(3,3,2),(2,3),(3,2),(1,3),(3,1),(1,5),(5,1)]:
    for h in H:
        hs=[h]*len(ss)
        ok,_=prove(C,gam,hs,ss,cap=3000)
        if ok: print("FOUND",h,"scales",ss,flush=True); sys.exit()
    print(ss,"none",flush=True)
