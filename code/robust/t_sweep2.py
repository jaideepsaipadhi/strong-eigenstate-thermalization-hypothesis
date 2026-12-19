import gen_t as G, itertools, sys
D=int(sys.argv[1])
for bits in itertools.product((0,1),repeat=D):
    if not bits[-1]: continue
    for c0 in (0,1):
        t=frozenset(([0] if c0 else [])+[e for i,b in enumerate(bits,1) if b for e in (i,-i)])
        C=G.Circuit(t); res=[]
        for cyc in G.base_cycles(t):
            found=None
            for g in sorted(cyc,key=lambda s:(len(s),sorted(s))):
                for be in (2,3,4):
                    for q in range(1,13):
                        for r in range(-2*q*D,2*q*D+1):
                            if C.prove(sorted(g),[],q,r,base_exp=be,cap=3000)[0]: found=(sorted(g),2**be,(q,r)); break
                        if found: break
                    if found: break
                if found: break
            res.append(found or ('NONE',[sorted(x) for x in cyc]))
        print(sorted(t),"all certified" if all(x[0]!='NONE' for x in res) else "OPEN",res,flush=True)
