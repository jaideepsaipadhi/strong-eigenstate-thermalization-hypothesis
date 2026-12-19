import sys
sys.argv=['x']
exec(open('b0.py').read().split("for f,e in")[0])
def pmodf(a,f):  # a int poly, f int poly
    df=f.bit_length()-1
    while a and a.bit_length()-1>=df: a^=f<<(a.bit_length()-1-df)
    return a
def lau2mod(p,f):  # laurent (int,shift) -> poly mod f ; y^-1 = inverse mod f
    x,s=p; a=pmodf(x,f)
    # multiply by y^{-s}: compute inverse of y mod f
    inv=None
    df=f.bit_length()-1
    # y^{-1} = (f - f0)/y  since f0=1: f = y*g + 1 -> y*g = 1 mod f  -> y^{-1}=g
    g=f>>1
    for _ in range(s): a=pmodf(cm(a,g),f)
    return a
def mulmod(a,b,f): return pmodf(cm(a,b),f)
def matmul(A,B,f): return [[ __import__('functools').reduce(lambda u,w:u^w,[mulmod(A[i][k],B[k][j],f) for k in range(4)],0) for j in range(4)] for i in range(4)]
def matvec(A,v,f): return [__import__('functools').reduce(lambda u,w:u^w,[mulmod(A[i][k],v[k],f) for k in range(4)],0) for i in range(4)]
import sys as S
lay=S.argv_lay if hasattr(S,'argv_lay') else '/tmp/l101z.txt'
M=loadM(lay)
def factor_comps(L):
    # irreducible factors of y^L-1 over F2 by trial division
    f=(1<<L)|1;res=[];d=2
    while f>1:
        if pmodf(f,d)==0 and all(pmodf(d,e)!=0 for e in range(2,d) if e.bit_length()<=d.bit_length()//2+1 and e>1) :
            res.append(d)
            while pmodf(f,d)==0:
                # divide
                q=0;r=f;dd=d.bit_length()-1
                while r and r.bit_length()-1>=dd: s=r.bit_length()-1-dd;q|=1<<s;r^=d<<s
                f=q
        d+=1
    return res
from math import gcd
for L in [7,9,11,13,15,17]:
    comps=factor_comps(L);per=[]
    for f in comps:
        Mf=[[lau2mod(M[i][j],f) for j in range(4)] for i in range(4)]
        # vector: chain code 6291562 cells -> v(y) mod f
        code=0x6291562;v=[0]*4;c=0
        while code>>(4*c):
            b=(code>>(4*c))&15
            for a in range(4):
                if b>>a&1: v[a]^=pmodf(1<<c,f)
            c+=1
        w=matvec(Mf,v,f);t=1
        while w!=v: w=matvec(Mf,w,f);t+=1
        per.append((f.bit_length()-1,t))
    from functools import reduce
    lc=reduce(lambda a,b:a*b//gcd(a,b),[p for _,p in per],1)
    print("L",L,"components (deg,period):",per,"lcm",lc,"product",reduce(lambda a,b:a*b,[p for _,p in per],1))
