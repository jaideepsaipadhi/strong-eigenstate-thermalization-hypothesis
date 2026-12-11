import stim,numpy as np,sympy as sp
y=sp.symbols('y')
def Mpoly(layers,N=24):
    T=stim.Tableau(N)
    for t,off in layers:
        for c in range(0,N,2): T.append(t,[(c+off)%N,(c+off+1)%N])
    nc=N//2; M=[[0]*4 for _ in range(4)]
    for j,(p,q) in enumerate([('X',0),('X',1),('Z',0),('Z',1)]):
        out=T.x_output(q) if p=='X' else T.z_output(q)
        for s in range(N):
            v=out[s]; cell,k=divmod(s,2); e=cell if cell<nc//2 else cell-nc
            if v in(1,2): M[k][j]+=y**(e+6)
            if v in(2,3): M[2+k][j]+=y**(e+6)
    return sp.Matrix(M)
cnt=0;tot=0
for trial in range(40):
    layers=[(stim.Tableau.random(2),i%2) for i in range(4)]
    M=Mpoly(layers); found=[]
    for k in range(-5,6):
        A=M-y**(k+6)*sp.eye(4)
        if sp.Poly(sp.expand(A.det()),y,modulus=2).is_zero: found.append(k)
    tot+=1; cnt+=bool(found); print(trial,found)
print("gliders:",cnt,"/",tot)
