import pickle, sympy as sp
y,l=sp.symbols('y l')
M=pickle.load(open('M.pkl','rb'))
S=2  # multiply by y^2 to clear negatives
Mp=sp.Matrix(4,4,lambda i,j: sum(y**(e+S) for e in M[i][j]))
for k in range(-4,5):
    # eigenvalue y^k of M  <=> det(Mp - y^(k+S) I)==0 over GF(2)(y)
    kk=k+S
    if kk<0: continue
    A=Mp - y**kk*sp.eye(4)
    dt=sp.Poly(sp.expand(A.det()),y,modulus=2)
    print(k, dt.is_zero)
A=Mp - y**3*sp.eye(4)
# nullspace over GF(2)(y): do gaussian elimination with sympy polys mod 2
from sympy import GF
dom=sp.polys.domains.FF(2)[y].get_field()
from sympy.polys.matrices import DomainMatrix
D=DomainMatrix.from_Matrix(A).convert_to(dom)
ns=D.nullspace()
print(ns.to_Matrix())
