exec(open('/tmp/cl/kern.py').read().split("K,Dc=kernel(MM)")[0]+open('/tmp/cl/kern.py').read().split("for P in K: print('   ',fmt(P))")[1])
import types
Dc=[One,frozenset({-1}),One,frozenset({1}),One]
_Dt=Dt_of
Dt_of=lambda MM:Dc
for box in [(4,4),(6,6),(8,8)]:
  print('D~=1+y^-1 t+t^2+y t^3+t^4, box',box,'-> (dimK, trivial, nontrivial, smallest):',nontrivial(None,*box))
