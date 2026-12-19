import gen_t as G, itertools, sys
def prim(t):
    D=max(t)
    return not any(all(e%m==0 for e in t) for m in range(2,D+1))
D=4
for bits in itertools.product((0,1),repeat=D):
    if not bits[-1]: continue
    for c0 in (0,1):
        t=frozenset(([0] if c0 else [])+[e for i,b in enumerate(bits,1) if b for e in (i,-i)])
        if not prim(t) or t==frozenset({D,-D}): continue
        C=G.Circuit(t); res=[]
        for cyc in G.base_cycles(t):
            found=None
            for g in sorted(cyc,key=lambda s:(-max(s),len(s))):
                if max(g)==D: found=(sorted(g),'light-cone'); break
            if not found:
                for g in sorted(cyc,key=lambda s:(len(s),sorted(s))):
                    for be in (2,4,6):
                        for q in (1,2,3,4,6,8):
                            for r in range(-D*q,D*q+1):
                                if C.prove(sorted(g),[],q,r,base_exp=be,cap=2500)[0]: found=(sorted(g),2**be,(q,r)); break
                            if found: break
                        if found: break
                    if found: break
            res.append(found or ('NONE',[sorted(x) for x in cyc]))
        print(sorted(t),"ALL" if all(x[0]!='NONE' for x in res) else "OPEN",res,flush=True)
