import pickle, itertools, numpy as np, sys
order,trans,val=pickle.load(open("cgraph.pkl","rb")); N=len(order); val=np.array(val)
T={(kb,ab):np.array([trans[(s,kb,ab)] for s in range(N)]) for kb in (0,1) for ab in (0,1)}
Z=T[(0,0)]
def f_word(w):
    f=np.arange(N)
    for l in w: f=T[l][f]
    return f
L=int(sys.argv[1])
letters=[(0,0),(0,1),(1,0),(1,1)]
for n in range(1,L+1):
    for w in itertools.product(letters,repeat=n):
        if all(l==(0,0) for l in w): continue
        f=f_word(w)
        # idempotent power
        g=f.copy(); p=1
        seen={}
        while True:
            key=g.tobytes()
            if key in seen: break
            seen[key]=p; g=f[g]; p+=1
        # find e = f^m idempotent
        e=f.copy(); m=1
        while not np.array_equal(e[e],e): e=f[e]; m+=1
        # zero orbit in blocks of length m*n
        zf=np.arange(N)
        for _ in range(m*n): zf=Z[zf]
        z=0; orbit=[]
        while z not in orbit: orbit.append(z); z=zf[z]
        if all(val[e[q]]==1 for q in orbit):
            print("IDEMPOTENT CLIQUE word",w,"power",m,flush=True); sys.exit()
    print("length",n,"none",flush=True)
