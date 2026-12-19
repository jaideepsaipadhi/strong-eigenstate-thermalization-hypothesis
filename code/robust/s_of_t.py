import gen_t as G, itertools, sys
def prim(t):
    D=max(t)
    for m in range(2,D+1):
        if all(e%m==0 for e in t): return False
    return True
for D in range(1,int(sys.argv[1])+1):
    for bits in itertools.product((0,1),repeat=D):
        if not bits[-1]: continue
        for c0 in (0,1):
            t=frozenset(([0] if c0 else [])+[e for i,b in enumerate(bits,1) if b for e in (i,-i)])
            if not prim(t) or t==frozenset({D,-D}): continue
            C=G.Circuit(t); out=None
            for s in range(1,7):
                for r in (-1,1):
                    ok,_=C.prove([0],[],2,r,base_exp=s,cap=6000)
                    if ok: out=(s,r); break
                if out: break
            print(f"t={sorted(t)} gamma=1 along (2,+-1): minimal base 2^{out[0] if out else None}  {out}",flush=True)
