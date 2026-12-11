exec(open('/tmp/cl/genC.py').read().split("random.seed(4);T0")[0])
import pickle
raw=pickle.load(open('/tmp/cl/best_2_6.pkl','rb'))
lay=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
M=Mmat_gen(2,lay);chi=charpoly(M);Dc=[chi.get(4-k,Z) for k in range(5)]
print('best depth-6 circuit: M offsets range',min(o for r in M for c in r for o in c),max(o for r in M for c in r for o in c))
print('D~ coefficients:',[sorted(c) for c in Dc])
print('Lambda image dims:',core_dim(Dc))
