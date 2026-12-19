import gen_t as G, sys
t=frozenset(eval(sys.argv[1])); g=sorted(eval(sys.argv[2])); C=G.Circuit(t)
for be in (2,3,4):
    for q in range(1,25):
        for r in range(-2*q*max(abs(e) for e in t),2*q*max(abs(e) for e in t)+1):
            ok,n=C.prove(g,[],q,r,base_exp=be,cap=int(sys.argv[3]) if len(sys.argv)>3 else 5000)
            if ok: print("FOUND base",2**be,"direction",(q,r)); sys.exit()
print("none")
