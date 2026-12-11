import stim,pickle
L=pickle.load(open('four_layer_window5_circuit.pkl','rb'))
def full(N):
    T=stim.Tableau(N)
    for xs,zs,off in L:
        t=stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(s.replace('_','I')) for s in xs],zs=[stim.PauliString(s.replace('_','I')) for s in zs])
        for c in range(0,N,2):
            T.append(t,[(c+off)%N,(c+off+1)%N])
    return T
N=40;T=full(N);ncell=N//2
# M[i][j] = polynomial (dict exponent->bit) : input generator j at cell 0 (j in X0,X1,Z0,Z1) -> output component i
gens=[('X',0),('X',1),('Z',0),('Z',1)]
M=[[set() for _ in range(4)] for _ in range(4)]
for j,(p,q) in enumerate(gens):
    out=T.x_output(q) if p=='X' else T.z_output(q)
    for site in range(N):
        v=out[site] # 0 I,1 X,2 Y,3 Z
        x= v in (1,2); z= v in (2,3)
        cell,k=divmod(site,2); e=cell if cell<ncell//2 else cell-ncell
        if x: M[k][j].add(e)
        if z: M[2+k][j].add(e)
print(M)
pickle.dump(M,open('M.pkl','wb'))
