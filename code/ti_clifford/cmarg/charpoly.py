import sys,itertools
OFF=200  # y-polys as ints, exponent e stored at bit e+OFF*k ; keep track of offset per product
def cm(a,b):
    r=0
    while b:
        if b&1:r^=a
        a<<=1;b>>=1
    return r
# Laurent poly = (int, shift): value = int * y^-shift
def mul(p,q): return (cm(p[0],q[0]),p[1]+q[1])
def add(p,q):
    s=max(p[1],q[1]); return ((p[0]<<(s-p[1]))^(q[0]<<(s-q[1])),s)
Z=(0,0);ONE=(1,0)
def loadM(f):
    L=open(f).read().split('\n');D=int(L[0].split()[1])
    M=[[ONE if i==j else Z for j in range(4)] for i in range(4)]
    for l in L[1:1+D]:
        b,s0,s1=l.split();A=[[int(b[4*i+j]) for j in range(4)] for i in range(4)]
        sh=[int(s0),int(s1),int(s0),int(s1)]
        N=[[Z]*4 for _ in range(4)]
        for i in range(4):
            mono=(1<<sh[i],0) if sh[i]>=0 else (1,-sh[i])
            for j in range(4):
                acc=Z
                for k in range(4):
                    if A[i][k]: acc=add(acc,M[k][j])
                N[i][j]=mul(mono,acc)
        M=N
    return M
def perm_sign_free_det(Mt):  # char 2: det = permanent
    tot={}
    for p in itertools.permutations(range(4)):
        # product of t-polys: entries dict deg->laurent
        prod={0:ONE}
        for i in range(4):
            e=Mt[i][p[i]];new={}
            for d1,a in prod.items():
                for d2,b in e.items():
                    new[d1+d2]=add(new.get(d1+d2,Z),mul(a,b))
            prod=new
        for d,v in prod.items(): tot[d]=add(tot.get(d,Z),v)
    return tot
def norm(p):
    x,s=p
    if x==0: return (0,0)
    while not x&1: x>>=1;s-=1
    return (x,s)
def ev1(p): return bin(p[0]).count('1')%2
def dev1(p):  # derivative at 1: count monomials with odd exponent (exponent = bitpos - shift)
    x,s=p;c=0;i=0
    while x:
        if x&1 and (i-s)%2: c+=1
        x>>=1;i+=1
    return c%2
def show(p):
    x,s=norm(p);i=0;out=[]
    while x:
        if x&1: out.append(str(i-s))
        x>>=1;i+=1
    return "y^{"+",".join(out)+"}"
for f in sys.argv[1:]:
    M=loadM(f)
    Mt=[[{0:M[i][j]} if i!=j else {0:M[i][j],1:ONE} for j in range(4)] for i in range(4)]
    cp=perm_sign_free_det(Mt)
    print(f)
    for d in sorted(cp):
        p=norm(cp[d]);print(" t^%d: %s  c(1)=%d c'(1)=%d"%(d,show(p) if p[0] else "0",ev1(p),dev1(p)))
    # also M(1)
