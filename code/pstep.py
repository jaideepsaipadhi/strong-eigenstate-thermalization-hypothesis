import sympy as sp
c,s=sp.symbols('c s',real=True)
# Pauli mult table: (a,b)->(phase,res); 'I','X','Y','Z'
M={('I',p):(1,p) for p in 'IXYZ'}; M.update({(p,'I'):(1,p) for p in 'IXYZ'})
for p in 'XYZ': M[(p,p)]=(1,'I')
for a,b,r in [('X','Y','Z'),('Y','Z','X'),('Z','X','Y')]: M[(a,b)]=(sp.I,r); M[(b,a)]=(-sp.I,r)
def mul(A,B):
    R={}
    for sa,ca in A.items():
        for sb,cb in B.items():
            keys=set(dict(sa))|set(dict(sb)); da,db=dict(sa),dict(sb); ph=1; out={}
            for k in keys:
                f,r=M[(da.get(k,'I'),db.get(k,'I'))]; ph*=f
                if r!='I': out[k]=r
            key=tuple(sorted(out.items())); R[key]=sp.expand(R.get(key,0)+ph*ca*cb)
    return {k:v for k,v in R.items() if v!=0}
def single(j,p):
    nb={((j-1,'Z'),(j+1,'Z'))}
    if p=='Z': return {tuple(sorted([(j,'Y'),(j-1,'Z'),(j+1,'Z')])):-c, tuple(sorted([(j,'X'),(j-1,'Z'),(j+1,'Z')])):-s}
    if p=='X': return {tuple(sorted([(j,'X'),(j-1,'Z'),(j+1,'Z')])):-c, tuple(sorted([(j,'Y'),(j-1,'Z'),(j+1,'Z')])):s}
    if p=='Y': return {((j,'Z'),):-1}
def step(A):
    R={}
    for key,co in A.items():
        T={():co}
        for (j,p) in key: T=mul(T,single(j,p))
        for k,v in T.items(): R[k]=sp.expand(R.get(k,0)+v)
    return {k:sp.expand(v.subs(s**2,1-c**2)) for k,v in R.items() if sp.expand(v)!=0}
A={((0,'Z'),):1}
for d in range(1,6):
    A=step(A)
    F=sum((1 if dict(k).get(0,'I') in 'IZ' else -1)*v*sp.conjugate(v) for k,v in A.items())
    F=sp.simplify(sp.expand(F).subs(s**2,1-c**2))
    th=sp.symbols('th'); Fs=sp.simplify(sp.trigsimp(F.subs({c:sp.cos(th),s:sp.sin(th)})))
    print(d,len(A),sp.factor(sp.expand(F)),' | in th=2h:',Fs, ' h=1.1:',float(F.subs({c:sp.cos(2.2),s:sp.sin(2.2)})))
