import sys
txt=sys.stdin.read().split('\n')
mono=[tuple(map(int,l.split())) for l in txt[1:] if l.strip()]
# field F_{2^d} = F2[y]/(f): elements as ints
def fmulmod(a,b,f):
    r=0;d=f.bit_length()-1
    while b:
        if b&1:r^=a
        b>>=1;a<<=1
        if a>>d&1:a^=f
    return r
def finv(a,f):
    # brute force (small fields)
    d=f.bit_length()-1
    for x in range(1,1<<d):
        if fmulmod(a,x,f)==1:return x
def ypow(e,f):
    d=f.bit_length()-1;N=(1<<d)-1
    e%=N if N>0 else 1
    r=1;b=2 if d>1 else 1
    if f==0b11: return 1  # y=1 field F2: y = 1
    b=2%f if f.bit_length()>2 else 1
    while e:
        if e&1:r=fmulmod(r,b,f)
        b=fmulmod(b,b,f);e>>=1
    return r
def chi_at(f):
    c=[0]*5
    for k,e in mono: c[k]^=ypow(e,f)
    return c  # coefficients t^0..t^4
def pdeg(p):
    while p and p[-1]==0:p.pop()
    return len(p)-1
def pmod(a,b,f):
    a=a[:];db=pdeg(b[:]);b=b[:db+1];inv=finv(b[-1],f)
    while pdeg(a)>=db and pdeg(a)>=0:
        da=pdeg(a);q=fmulmod(a[da],inv,f)
        for i in range(db+1): a[da-db+i]^=fmulmod(q,b[i],f)
        a=a[:da] if a[da]==0 else a
    return a
def pgcd(a,b,f):
    while pdeg(b[:])>=0:
        a,b=b,pmod(a,b,f)
    return pdeg(a[:])
out=[]
for name,f in (("y=1",0b11),("F4",0b111),("F8a",0b1011),("F8b",0b1101)):
    c=chi_at(f)
    dc=[c[1],0,c[3],0]  # derivative: c1 + 3c3 t^2 = c1 + c3 t^2
    out.append(pgcd(c,dc,f))
print(" ".join(map(str,out)))
