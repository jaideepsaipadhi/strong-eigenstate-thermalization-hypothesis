import sys,galois,numpy as np,itertools
sys.argv=['x']
exec(open('b0.py').read().split("for f,e in")[0])
M=loadM('/tmp/l101z.txt')
for L in [11,13]:
    irr=galois.Poly([1]*L,field=galois.GF(2));F=galois.GF(2**(L-1),irreducible_poly=irr);q=2**(L-1)
    y=F(2)
    def ev(p):
        x,s=p;val=F(0);i=0
        while x:
            if x&1: val+= y**((i-s)%L)
            x>>=1;i+=1
        return val
    A=F([[ev(M[i][j]) for j in range(4)] for i in range(4)])
    roots=A.characteristic_poly().roots()
    g=F.primitive_element
    lg=lambda a:int(np.log(a)) if False else int(a.log())
    O=F(1);base={'zeta':y,'1+z':O+y,'1+z+z2':O+y+y*y,'1+z3':O+y**3,'z+z^-1':y+y**(L-1)}
    print("L",L,"eigen logs:",[lg(r) for r in roots],"mod",q-1)
    bl={k:lg(v) for k,v in base.items()};print("  base logs:",bl)
    # search r = prod base^e with small |e|<=3
    names=list(bl)
    for r in roots:
        lr=lg(r);found=None
        for es in itertools.product(range(-3,4),repeat=len(names)):
            if sum(e*bl[n] for e,n in zip(es,names))%(q-1)==lr: found=dict(zip(names,es));break
        print("  eigenvalue log",lr,"=",found)
