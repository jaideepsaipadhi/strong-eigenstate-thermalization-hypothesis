import gen_t as G, sys
from adaptive_prover import prove
t=frozenset(eval(sys.argv[1])); gam=sorted(eval(sys.argv[2])); C=G.Circuit(t); D=max(t)
for s in (2,3,4,5,6):
    for q in range(1,17):
        for r in range(0,D*q+1):
            ok,_=prove(C,gam,[(q,r)],s,cap=4000)
            if ok: print("FOUND",(q,r),"base",2**s,flush=True); sys.exit()
    print("base",2**s,"none",flush=True)
