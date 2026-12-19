import sys
src=open('/tmp/p2b.py').read()
exec(src.split("from collections import Counter")[0])
y=Gf(2)
def small_rep(k):
    # find Laurent poly with few terms in [-12,12] equal to k (true coords)
    import itertools
    for t in range(1,4):
        for E in itertools.combinations(range(-12,13),t):
            s=Gf(0)
            for e in E: s+= y**e if e>=0 else (y**(-e))**-1
            if s==k: return E
    return None
for wstr,kint in hits[:12]:
    ktrue=Gf(kint)*y**80
    print(wstr, small_rep(ktrue))
