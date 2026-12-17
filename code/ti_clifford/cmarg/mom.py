exec(open('/tmp/theta.py').read().split("G=None")[0])
def tpow(e):
    if e>=0:
        r={0}
        for _ in range(e): r=smul(r,tauS)
        return r
    r={0};s=sinv(tauS)
    for _ in range(-e): r=smul(r,s)
    return r
def mom(g,e): return len({x for x in g if -x in tpow(e)})%2
for v1,w2 in (({0,2},{1}),({0,1,3},{2}),({1},{0,2,3})):
    c1,c0=cc(v1,w2);W=4
    for K in (5,6):
        m=2**K-1
        E=[2**K-2]+[2**K-2**k-2**(j+1) for k in range(1,K+1) for j in range(0,K+3)]
        E1=[2**K-1]+[2**K-1-2**k for k in range(1,K+3)]+[2**K-1-2**k for k in range(1,K+1)]
        # c1 part: tau^{2^K-1}(1 + w + S_K): w=sum_{k>=1} sigma^{2^k} -> tau^{2^K-1-2^k} for all k>=1 ; S_K same for k<=K -> cancels for k<=K
        E1=[2**K-1]+[2**K-1-2**k for k in range(K+1,K+4)]
        pred=(sum(mom(c0,e) for e in E if e>=-12)+sum(mom(c1,e) for e in E1 if e>=-12))%2
        print(K,"pred",pred,"exact",val(*obs_word(m,'rev'),c1,c0))
