import sys,galois,math,random
GF=galois.GF(2)
L=open(sys.argv[1]).read().split();k=int(L[0]);rows=L[1:]
def cols(d): return [int(rows[d*k+j],16) for j in range(k)]
def apply(cs,v):
    r=0;j=0
    while v:
        if v&1: r^=cs[j]
        v>>=1;j+=1
    return r
def bm(s):
    # Berlekamp-Massey over GF(2): returns connection poly as int (bit i = coeff x^i)
    C=1;B=1;Lc=0;m=1
    for n in range(len(s)):
        d=s[n]
        for i in range(1,Lc+1):
            if C>>i&1: d^=s[n-i]
        if d==0: m+=1
        elif 2*Lc<=n:
            T=C;C^=B<<m;Lc=n+1-Lc;B=T;m=1
        else: C^=B<<m;m+=1
    return C,Lc
random.seed(1)
lcm=1;nil=0
for d in range(2):
    cs=cols(d);mp=GF([1]) ;mpoly=galois.Poly([1],field=GF)
    for trial in range(4):
        u=random.getrandbits(k);v=random.getrandbits(k);s=[];w=v
        for i in range(2*k+4):
            s.append(bin(u&w).count('1')&1);w=apply(cs,w)
        C,Lc=bm(s)
        # minimal poly = reciprocal of connection poly of degree Lc
        coeffs=[(C>>i)&1 for i in range(Lc+1)]  # C(x)=sum c_i x^i ; minpoly = x^Lc C(1/x)
        p=galois.Poly(coeffs,field=GF)  # coeffs high->low order = c_0..c_Lc => x^Lc*C(1/x)
        mpoly=galois.lcm(mpoly,p)
    fs,es=mpoly.factors()
    for f,e in zip(fs,es):
        if f.degree==1 and f.coeffs[-1]==0: nil=max(nil,e);continue
        o=(2**f.degree-1)*(2**math.ceil(math.log2(e)) if e>1 else 1)
        lcm=lcm*o//math.gcd(lcm,o)
    print("A%d minpoly deg %d factors:"%(d,mpoly.degree),sorted((f.degree,e) for f,e in zip(fs,es)),file=sys.stderr)
mult=1
while lcm*mult<max(nil,1)*4: mult*=2
Lp=lcm*mult
print(f"Lp bits {Lp.bit_length()}, nil {nil}",file=sys.stderr)
print(format(Lp,'x'))
