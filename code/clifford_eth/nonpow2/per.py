# period T of M=[[0,1],[1,a(y)]] over R_q=F2[y]/(y^q-1), elements as q-bit ints
import sys
def mul(a,b,q):
    r=0
    while b:
        if b&1: r^=a
        b>>=1; a=((a<<1)|(a>>(q-1)))&((1<<q)-1)
    return r
def mm(A,B,q):
    return [[mul(A[0][0],B[0][0],q)^mul(A[0][1],B[1][0],q),mul(A[0][0],B[0][1],q)^mul(A[0][1],B[1][1],q)],
            [mul(A[1][0],B[0][0],q)^mul(A[1][1],B[1][0],q),mul(A[1][0],B[0][1],q)^mul(A[1][1],B[1][1],q)]]
for q in range(3,26):
    a=(1|2|(1<<(q-1)))  # 1+y+y^-1
    M=[[0,1],[1,a]];I=[[1,0],[0,1]];P=M;t=1
    while P!=I and t<5_000_000: P=mm(P,M,q);t+=1
    print(q, t, round(2**(2*q)/t,1) if P==I else None)
