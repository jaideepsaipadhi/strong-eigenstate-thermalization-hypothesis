exec(open('/tmp/cl/lazy2.py').read())
import pickle,glob
raw=pickle.load(open(glob.glob('/tmp/cl/cand_b_4_*.pkl')[0],'rb'))
lay=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
L=2*(2*900+20);Ui=build(L,2,lay)
exec(open('/tmp/cl/gen_qca.py').read().split("if __name__")[0].split("def build")[0])
src=open('/tmp/cl/gen_qca.py').read();exec(src[src.index("def ring_value"):src.index("def test_circuit")])
for w,s0 in [('XXZXYYZ',0),('XXZYZZY',0),('ZYXYZXX',1)]:
  O=stim.PauliString(L)
  for i,c in enumerate(w): O[L//2+s0+i]=c
  cur=O;a=[0]
  for d in range(1,800): cur=Ui(cur);a.append(0 if O.commutes(cur) else 1)
  a=np.array(a);zp=[p for p in range(1,129) if not a[p::p].any()]
  out=None
  if zp:
    p=zp[0]
    for q in (64,128,256):
      sh=p*((len(w)//2+2)//p+1)
      out=ring_value(lay,2,q,s0,w,p,sh)
      if out: out=(q,out);break
  print(w,s0,'fully commuting U^p-orbit for p:',zp[:5],' ring eigenstate violation (cells, value):',out,flush=True)
