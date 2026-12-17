import sys
W0=int(sys.argv[1])
sys.argv=['x','1001010011','0110',str(W0)]
exec(open('as7.py').read().split("for kpow")[0])
facs=tp.factors()[0]
F7=[f for f in facs if f.degree==7][0];F2=[f for f in facs if f.degree==2][0]
G7=galois.GF(2**7,irreducible_poly=F7);G4=galois.GF(4,irreducible_poly=F2)
def ev(S,f,G):
    p=toP(S,40)%f;val=G(int("".join(str(int(x)) for x in p.coeffs.tolist()),2)) if p.degree>=0 else G(0)
    y40=G(2)**40;return val/y40
out=[]
for bits in range(1,1<<(2*W)):
    v=[{c for c in range(W) if bits>>(2*c)&1},{c for c in range(W) if bits>>(2*c+1)&1}]
    g,c1=g_of(v);c=cls(form(v))
    if not c:
        a7=ev(g,F7,G7);b7=ev(c1,F7,G7);a2=ev(g,F2,G4);b2=ev(c1,F2,G4)
        print(hex(bits),"F128 (g,c1)=",a7,b7,"ratio",(a7/b7 if b7!=0 else None),"| F4",a2,b2)
