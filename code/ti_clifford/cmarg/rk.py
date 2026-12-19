exec(open('/tmp/theta.py').read().split("G=None")[0])
sig=sinv(tauS)
u=sinv(Th)
for v1,w2 in (({0,2},{1}),({0,1,3},{2}),({1},{0,2,3})):
    c1,c0=cc(v1,w2)
    F=smul(c0,u)^set(c1)
    sF=smul(sig,F)
    for K in (4,5,6):
        pred=(int(0 in sF)+int(2**(K+1) in sF))%2
        print(K,"pred",pred,"exact",val(*obs_word(2**K-1,'rev'),c1,c0))
