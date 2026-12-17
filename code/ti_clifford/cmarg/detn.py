import sys
from sympy import symbols, Poly, factor_list
y=symbols('y')
txt=sys.stdin.read().split('\n')
mono=[tuple(map(int,l.split())) for l in txt[1:] if l.strip()]
lo=min(e for k,e in mono)
c={k:Poly(0,y,modulus=2) for k in range(5)}
for k,e in mono: c[k]=c[k]+Poly(y**(e-lo),y,modulus=2)
D=c[1]*c[2]*c[3]+c[1]*c[1]*Poly(y**lo if lo>0 else 1,y,modulus=2)*0+c[1]**2*Poly(y**(-lo) if lo<0 else 1,y,modulus=2)+c[3]**2*Poly(y**(-lo) if lo<0 else 1,y,modulus=2)
# strip y factors
while not D.is_zero and D.eval(0)==0: D=D.exquo(Poly(y,y,modulus=2))
fl=factor_list(D.as_expr(),modulus=2)[1] if not D.is_zero else []
rep=sum(Poly(f,y,modulus=2).degree()*(e-1) for f,e in fl)
sq=all(e%2==0 for f,e in fl)
print(f"degD={D.degree() if not D.is_zero else '-'} repeated_deg={rep} nfactors={len(fl)} perfect_square={sq}")
