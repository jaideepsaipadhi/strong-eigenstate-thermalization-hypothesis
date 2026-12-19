exec(open('/tmp/dict.py').read().split("X=[];Y=[]")[0])
def qv(code):
    v=[set() for _ in range(4)];w=0
    while code>>(4*w): w+=1
    for c in range(w):
        bb=(code>>(4*c))&15
        for a in range(4):
            if bb>>a&1: v[a]^={c}
    q=set()
    for a in range(4):
        for b in range(4):
            if not v[a] or not v[b]: continue
            q^=mul(mul({(0,-e) for e in v[a]},adj[sig[a]][b]),{(0,e) for e in v[b]})
    return q
def describe(code,label):
    q=qv(code); g={(a+1,b) for (a,b) in q}
    h=g
    for k in range(1,130):
        h=cart(h)
        if not h: break
    bydeg={}
    for (a,b) in q: bydeg.setdefault(a,[]).append(b)
    print(f"{label} {code:x}: #monomials {len(q)}, t-degrees {sorted(bydeg)}, y-range per t-degree",{d:(min(v),max(v),len(v)) for d,v in sorted(bydeg.items())},
          f"| Cartier kills it after {k} steps" if not h else "| survives")
for c in [0x6001d72,0x6291562,0xe8a422b]: describe(c,"CHAIN")
import random
random.seed(1)
for _ in range(3):
    c=random.getrandbits(28)|1|(1<<24)
    describe(c,"random")
