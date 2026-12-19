import sys
from sympy import symbols, Poly, factor_list
t=symbols('t')
txt=sys.stdin.read().split('\n')
mono=[tuple(map(int,l.split())) for l in txt[1:] if l.strip()]
par=[0]*5
for k,e in mono: par[k]^=1
p=Poly(sum(par[k]*t**k for k in range(5)),t,modulus=2)
fl=factor_list(p.as_expr(),modulus=2)[1]
print("chi(t,1)=",p.as_expr(),"factors",[(str(f),e) for f,e in fl])
