import gen_t as G, itertools, sys
from adaptive_prover import prove
t=frozenset(eval(sys.argv[1])); gam=sorted(eval(sys.argv[2])); C=G.Circuit(t); D=max(t)
H=[(q,r) for q in range(1,7) for r in range(0,D*q+1)]
for s in (2,3,4):
    for p in (1,2):
        for hs in itertools.product(H,repeat=p):
            ok,_=prove(C,gam,list(hs),s,cap=3000)
            if ok: print("FOUND",hs,"base",2**s,flush=True); sys.exit()
    print("base",2**s,"none",flush=True)
