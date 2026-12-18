import galois,itertools
GF=galois.GF(2)
for k in range(3,8):
    R=galois.Poly([1]+[0]*(2**k-2)+[1],field=GF)  # y^(2^k-1)+1
    fs,_=R.factors(); fs=list(fs)
    found=[]
    for r in range(1,len(fs)+1):
        if len(found)>5: break
        for sub in itertools.combinations(range(len(fs)),r):
            P=galois.Poly([1],field=GF)
            for i in sub: P*=fs[i]
            c=P.coefficients(order='asc')
            odd=[i for i in range(1,len(c),2) if c[i]]
            if odd==[3]:
                found.append((P.degree,[fs[i].degree for i in sub]))
    found.sort(reverse=True)
    print("k",k,"#factors",len(fs),"P|y^(2^k-1)+1 with odd part y^3:",found[:6],flush=True)
