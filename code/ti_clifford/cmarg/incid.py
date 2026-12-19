import galois,numpy as np,random,sys,networkx as nx,time
random.seed(1)
for n in [int(a) for a in sys.argv[1:]]:
    F=galois.GF(2**n);q=2**n;s=2**(n//2)
    g=F.primitive_element
    T1=[g**((s-1)*k) for k in range(s+1)]
    Tw=[x**s for x in T1]
    def trace(x):
        t=x;acc=x
        for _ in range(n-1): t=t*t;acc=acc+t
        return int(acc)
    for trial in range(3):
        while True:
            c=F(random.randrange(1,q))
            if trace(c)==0: break
        # adjacency: commute iff Tr(c a b^s)==0 ; independent set in anticommute graph = clique in commute graph
        Gc=nx.Graph();Gc.add_nodes_from(range(s+1))
        ca=[c*a for a in T1]
        for i in range(s+1):
            for j in range(i+1,s+1):
                if trace(ca[i]*Tw[j])==0: Gc.add_edge(i,j)
        t0=time.time()
        try:
            w=max(len(C) for C in nx.find_cliques(Gc)) if s+1<=257 else None
        except Exception as e: w=None
        # greedy lower bound
        best=0
        for r in range(200):
            order=list(range(s+1));random.shuffle(order);C=[]
            for v in order:
                if all(Gc.has_edge(v,u) for u in C): C.append(v)
            best=max(best,len(C))
        print(f"n={n} |T1|={s+1} c#{trial}: max commuting set exact={w} greedy>={best}  (n={n}, q^1/4={q**0.25:.1f}, log2|T1|={np.log2(s+1):.1f})",flush=True)
