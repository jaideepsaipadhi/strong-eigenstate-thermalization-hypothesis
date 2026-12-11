import stim
from mpoly import full
N=60;T=full(N)
comp={'x0':[2,4,5,6],'x1':[0,1,2,3,4,5,6],'z0':[1,2,5,7],'z1':[0,1,3]}  # exponents after dividing by y^4
def op(shift):
    p=stim.PauliString(N)
    for key,ex in comp.items():
        q=int(key[1]); typ=key[0]
        for e in ex:
            s=2*((e+shift)%(N//2))+q
            cur=p[s]; x=cur in(1,2); z=cur in(2,3)
            if typ=='x': x^=1
            else: z^=1
            p[s]=[0,1,3,2][x+2*z] if False else (0 if not x and not z else (1 if x and not z else (2 if x and z else 3)))
    return p
O=op(0); UO=T(O)
for sh in range(-3,4):
    P=op(sh)
    if UO.commutes(P) and (UO*P).weight==0: print("U O U^dag = ±τ^%d O"%sh, UO.sign*P.sign)
print("weight",O.weight, "support cells", sorted({i//2 for i in range(N) if O[i]}))
print("translates commute:", all(O.commutes(op(j)) for j in range(N//2)))
