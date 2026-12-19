import gen_t as G, sys, itertools
t=frozenset(eval(sys.argv[1])); g=sorted(eval(sys.argv[2])); C=G.Circuit(t)
C.KT=60
for be in (2,3,4,5,6):
    for q in (2,4,6,8,1,3,5):
        for r in range(-3*q,3*q+1):
            ok,n=C.prove(g,[],q,r,base_exp=be,cap=4000)
            if ok: print("FOUND base",2**be,"direction",(q,r),flush=True); sys.exit()
    print("base",2**be,"none",flush=True)
