import gen_t as G, itertools, sys
Dmax=int(sys.argv[1])
dirs=[(q,r) for q in (1,2,4,8) for r in range(-8,9) if (q,r)!=(0,0)]
for D in range(1,Dmax+1):
    for bits in itertools.product((0,1),repeat=D):
        if not bits[-1]: continue
        for c0 in (0,1):
            t=frozenset(([0] if c0 else [])+[e for i,b in enumerate(bits,1) if b for e in (i,-i)])
            C=G.Circuit(t); cyc=G.base_cycles(t); rep=[]
            allok=True
            for c in cyc:
                found=None
                for g in sorted(c,key=lambda s:(len(s),sorted(s))):
                    for be in (2,3):
                        for q,r in dirs:
                            ok,_=C.prove(sorted(g),[],q,r,base_exp=be,cap=20000)
                            if ok: found=(sorted(g),q,r,2**be); break
                        if found: break
                    if found: break
                rep.append(found if found else ('NONE',[sorted(x) for x in c]))
                allok&= found is not None
            even=all(e%2==0 for e in t)
            print(f"t={sorted(t)} even-only={even} base cycles={len(cyc)} all thermal-certified={allok}",flush=True)
            for x in rep: print("    ",x,flush=True)
