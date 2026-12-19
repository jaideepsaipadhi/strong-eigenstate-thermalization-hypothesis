import sys
from sympy import symbols, Poly, Matrix, GF
y=symbols('y')
txt=sys.stdin.read().split('\n')
mono=[tuple(map(int,l.split())) for l in txt[1:] if l.strip()]
lo=min(e for k,e in mono)
c={k:Poly(0,y,modulus=2) for k in range(5)}
for k,e in mono: c[k]=c[k]+Poly(y**(e-lo),y,modulus=2)
def sqdeg(p):
    if p.is_zero: return -1
    g=p.gcd(p.diff(y)); 
    # repeated part degree (char 2: derivative may vanish on squares; use gcd with derivative)
    return g.degree()
def strip(p):  # remove y^k factors
    while not p.is_zero and p.eval(0)==0: p=p.exquo(Poly(y,y,modulus=2))
    return p
r1=strip(c[1]).gcd(strip(c[3])).degree()
R=strip(c[1]+c[2]+c[3]); r3=sqdeg(R)
# resultant of chi (deg4 in t) and chi_t = c3 t^2 + c1 (deg 2): Sylvester 6x6
a=[c[4],c[3],c[2],c[1],c[0]]  # t^4..t^0
b=[c[3],Poly(0,y,modulus=2),c[1]]  # t^2..t^0
S=[[Poly(0,y,modulus=2)]*6 for _ in range(6)]
for i in range(2):
    for j,co in enumerate(a): S[i][i+j]=co
for i in range(4):
    for j,co in enumerate(b): S[2+i][i+j]=co
# determinant via fraction-free expansion (Bareiss over F2[y])
M=[row[:] for row in S];n=6;prev=Poly(1,y,modulus=2);sign=0
for k in range(n-1):
    if M[k][k].is_zero:
        sw=next((r for r in range(k+1,n) if not M[r][k].is_zero),None)
        if sw is None: D=Poly(0,y,modulus=2);break
        M[k],M[sw]=M[sw],M[k]
    for i in range(k+1,n):
        for j in range(k+1,n):
            M[i][j]=(M[i][j]*M[k][k]-M[i][k]*M[k][j]).exquo(prev)
    prev=M[k][k]
else:
    D=M[n-1][n-1]
D=strip(D)
r2=sqdeg(D) if not D.is_zero else 'D=0'
print(f"r1={r1} r2={r2} r3={r3} degD={D.degree() if not D.is_zero else '-'}")
