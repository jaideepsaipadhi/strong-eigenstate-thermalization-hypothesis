import sys
exec(open('as2.py').read().split("A1=toP")[0])
def ev_at(S,f,inv):  # evaluate poly with exps S at y (or 1/y) in F2[y]/f -> poly
    y=galois.Poly([1,0],field=GF)%f
    yi=pow(y, 2**f.degree-2, f) if True else None
    base=yi if inv else y
    r=galois.Poly([0],field=GF)
    for e in S: r=(r+pow(base,e,f))%f
    return r
def selfrec(f):
    d=f.degree;c=f.coeffs.tolist()
    return c==c[::-1]
for mode in ("product","symsum_for_selfrec"):
    fp=fn=0;miss=[]
    for bits in range(1,1<<(2*W)):
        v=[{c for c in range(W) if bits>>(2*c)&1},{c for c in range(W) if bits>>(2*c+1)&1}]
        z=not cls(form(v));pred=True
        for f in fac:
            A_a=ev_at(a,f,False); one=galois.Poly([1],field=GF)
            l =(ev_at(v[0],f,False)+(A_a+one)*ev_at(v[1],f,False))%f
            lp=(ev_at(v[0],f,True)+(A_a+one)*ev_at(v[1],f,True))%f
            # a(1/alpha) differs from a(alpha); rank-1 factor uses a(alpha) on both sides
            if mode=="product" or not selfrec(f): val=(l*lp)%f
            else:
                # partner coordinate at 1/alpha: swap roles, a evaluated at 1/alpha
                A_ai=ev_at(a,f,True)
                l2=(ev_at(v[0],f,True)+(A_ai+one)*ev_at(v[1],f,True))%f
                lp2=(ev_at(v[0],f,False)+(A_ai+one)*ev_at(v[1],f,False))%f
                val=(l*lp+l2*lp2)%f
            if val!=0: pred=False
        if pred and not z: fp+=1
        if z and not pred: fn+=1;miss.append(hex(bits))
    print(mode,"false-zero",fp,"missed",fn,miss[:4])
