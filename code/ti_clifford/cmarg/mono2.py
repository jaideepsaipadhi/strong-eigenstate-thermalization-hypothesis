exec(open('pdepth.py').read().split("def run(")[0])
def blk(v,L): return [(v>>(L-1-i))&1 for i in range(L)]
for Aexp in ([0,2,8],[0,2,8,14],[0,4,6,12],[0,2,10]):
    T0,T1,lam,n=build(Aexp)
    for Lb in (1,2,3):
        mod=2**Lb-1; gens=[]
        for nb in (1,2,3):
            for bs in itertools.product(range(2**Lb),repeat=nb):
                if sum(bs)%mod==0:
                    w=sum((blk(b,Lb) for b in bs),[]); M=GF(np.eye(2*n,dtype=int))
                    for x in w: M=(T1 if x else T0)@M
                    gens.append(M)
        F=[lam];fr=[lam]
        while fr:
            nf=[]
            for f in fr:
                for G in gens:
                    g=f@G
                    if np.linalg.matrix_rank(GF(np.array(F+[g])))>len(F): F.append(g);nf.append(g)
            fr=nf
        print(Aexp,"L",Lb,"full L-pump monoid span",len(F),"target",2*n-2,flush=True)
