exec(open('/tmp/cl/krylov.py').read().split('for p in ()')[0])
J=sp.Matrix([[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]])
def lp(e):  # Laurent poly mod 2 -> dict exp->1
  P=P2(e); return {m[0]-80 for m,c in zip(P.monoms(),P.coeffs())}
s=y**2+1+1/y+y**-2
for p in ('IXIYYZY','IYXIYYZ','IXXZXIX','XYZXY'):
  v=vecp(p); vb=v.subs(y,1/y)
  B=[None]+[sp.expand((vb.T*J*(A**n)*v)[0]) for n in (1,2,3)]
  # check identity B_n = U_{n-1}(s) B_1 (U_1=s, U_2=s^2+1 in char 2)
  okid=lp(B[2])==lp(sp.expand(s*B[1])) and lp(B[3])==lp(sp.expand((s**2+1)*B[1]))
  F=lp(sp.expand(B[1]*s**3))
  print(p,'2x2 identity holds:',okid,'| Lambda_4(B1 s^3) exps =0 mod4:',sorted(e for e in F if e%4==0))
