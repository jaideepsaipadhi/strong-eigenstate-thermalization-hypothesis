import sympy as sp
w,u,r2=sp.symbols('w u r2',positive=True)
def red(e):
    e=sp.expand(e)
    p=sp.Poly(e,u,r2)
    out=0
    for (i,j),co in p.terms():
        out+=co*(1-w**2/2)**(i//2)*u**(i%2)*2**(j//2)*r2**(j%2)
    return sp.expand(out)
s=(1-w**2)/(1+w**2); ch=2*w/(1+w**2)
k=sp.kronecker_product
I2=sp.eye(2);X=sp.Matrix([[0,1],[1,0]]);Y=sp.Matrix([[0,-sp.I],[sp.I,0]]);Z=sp.diag(1,-1)
D=(Y-Z)*r2/2;E=(Y+Z)*r2/2
a=(1+u)/2;c=(1-u)/2;b=w/2
P={'I':I2,'X':X,'Y':Y,'Z':Z}
for sgn,eta in [(1,-1),(-1,1)]:
    phi=sp.Matrix([a,sp.I*eta*b*r2/2,sp.I*eta*b*r2/2,c])
    rho=phi*sp.Matrix([[x.subs(sp.I,-sp.I) for x in phi]])
    Pab={'I':I2,'z':Z,'x':X,'y':Y}; Pstd={'I':I2,'z':D,'x':E,'y':X}
    # u*M = (1/(2 r2)) (1-4rho) mapped = (r2/4)(...)
    uM=sp.zeros(4,4)
    for A in Pab:
      for B in Pab:
        r=(k(Pab[A],Pab[B])*rho).trace()/4
        uM+=(r2/4*((1 if A+B=='II' else 0)-4*r))*k(Pstd[A],Pstd[B])
    tgt=(k(Z,I2)+k(I2,Z)-k(Y,I2)-k(I2,Y))/4
    R=uM-u*tgt
    nulls=[k(X,I2),k(I2,X),k(Z,Z),k(Y,Y),s*(k(Z,Y)+k(Y,Z))-sgn*ch*(k(Z,X)+k(X,Z)),(k(X,Y)+k(Y,X))+(k(Z,X)+k(X,Z))]
    coef=lambda Mat:{A+B:red(sp.together((k(P[A],P[B])*Mat).trace()/4)*1) for A in P for B in P}
    cR={kk:red(sp.expand((k(P[kk[0]],P[kk[1]])*R).trace()/4)) for kk in [A+B for A in P for B in P]}
    cN=[{kk:sp.simplify((k(P[kk[0]],P[kk[1]])*n).trace()/4) for kk in cR} for n in nulls]
    # outside span keys: those where all nulls vanish must have cR==0
    bad=[kk for kk in cR if all(cn[kk]==0 for cn in cN) and sp.simplify(cR[kk])!=0]
    print('sign',sgn,'components outside span:',bad)
    # within span: consistency of ZY vs YZ and ZX vs XZ, XY vs YX
    def g(kk):return sp.simplify(cR[kk])
    cond=[sp.simplify(g('XI')-0*1), ]
    print(' XI',g('XI'),' IX',g('IX'))
    print(' ZY-YZ',sp.simplify(g('ZY')-g('YZ')),' ZX-XZ',sp.simplify(g('ZX')-g('XZ')),' XY-YX',sp.simplify(g('XY')-g('YX')))
    # c4 from ZY: c4*s = g(ZY); c5 from XY: c5=g(XY); then ZX must equal -sgn*ch*c4 + c5
    c4=g('ZY')/s; c5=g('XY')
    print(' ZX consistency:',sp.simplify(red(sp.expand(sp.numer(sp.together(g('ZX')-(-sgn*ch*c4+c5)))))))
