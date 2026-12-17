exec(open('/tmp/obs2.py').read().split("# direct")[0])
# Laurent series as dict exp->bit, truncated above at TOP
TOP=200
def smul(X,Y,lo=-400):
    o={}
    for a in X:
        for b in Y:
            e=a+b
            if e<=TOP: o[e]=o.get(e,0)^1
    return {e for e,v in o.items() if v}
def sinv(X):
    m=min(X);Xs={e-m for e in X}  # unit power series
    inv={0}
    for _ in range(8):  # Newton: inv = inv*(2 - X*inv) -> char2: inv*X*inv
        inv=smul(smul(inv,inv),Xs)
        inv={e for e in inv if e<=TOP+60}
    # verify
    return {e-m for e in inv}
tauS=set(tau)
Th=set(tauS)
for _ in range(30):
    Th=tauS ^ sinv(Th)
    Th={e for e in Th if e<=TOP}
G=None
v1,w2={0,2},{1}
c1,c0=cc(v1,w2)
ti=sinv(tauS)
P={0}
ok=0
for m in range(1,21):
    P=smul(P,Th)
    Gm=smul(P,ti); Gm1=smul(smul(P,Th),ti)
    vv=(sum(1 for e in c0 if -e in Gm)+sum(1 for e in c1 if -e in Gm1))%2

    print(m,vv, val(*obs_word(m,"rev"),c1,c0))
