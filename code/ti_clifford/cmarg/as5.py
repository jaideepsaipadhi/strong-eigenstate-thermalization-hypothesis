import sys
exec(open('as4.py').read().split("for mode in")[0])
print("a",sorted(a),"b",sorted(b),"tau",sorted(tau),"factors",[str(f) for f in fac])
for bits in (0x1a6,0x269):
    v=[{c for c in range(W) if bits>>(2*c)&1},{c for c in range(W) if bits>>(2*c+1)&1}]
    print(hex(bits),"v1",sorted(v[0]),"v2",sorted(v[1]))
    one=galois.Poly([1],field=GF)
    for f in fac:
        A=ev_at(a,f,False);B=ev_at(b,f,False)
        l=(ev_at(v[0],f,False)+(A+one)*ev_at(v[1],f,False))%f
        lp=(ev_at(v[0],f,True)+(A+one)*ev_at(v[1],f,True))%f
        print("  f",f," a-b mod f",(A+B)%f," l",l," l'",lp)
    F=form(v);print("  form support size",len(F)," class after 40:",sorted(cls(F)))
