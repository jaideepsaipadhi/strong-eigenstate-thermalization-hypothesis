exec(open('/tmp/phisolve.py').read().split("# unknowns")[0])
for which in ('f','g'):
    for e in range(-6,7):
        x=({e},set()) if which=='f' else (set(),{e})
        if which=='f' and e==0: continue
        d=rv(Phi(*T1(*x)))^(Rm@rv(Phi(*x))%2).astype(np.uint8)
        d0=rv(Phi(*T0(*x)))^(Rm@rv(Phi(*x))%2).astype(np.uint8)
        print(which,e,"T1 diff",''.join(map(str,d)),"| T0 diff",''.join(map(str,d0)))
