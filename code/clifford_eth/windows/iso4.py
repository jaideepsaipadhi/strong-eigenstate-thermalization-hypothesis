exec(open('/tmp/cl/g6.py').read().split("which=sys.argv")[0])
exec(open('/home/claude/strong-eigenstate-thermalization-hypothesis/code/clifford_eth/windows/fastc.py').read().split('\nfor')[0])
import pickle,glob
raw=pickle.load(open(glob.glob('/tmp/cl/cand_b_4_*.pkl')[0],'rb'))
lay=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
C=Circuit(2,lay)
bits=lambda n:[ (n>>i)&1 for i in range(max(n.bit_length(),1))]
for s0,w,v in strings_gap(2,6):
  if s0!=1 or w not in ('XIYYZY','YXIYYZ','XXZXIX','XYZXY'+'X'): continue
  Lz=Lazy(C,v);ref=cseq('I'+w,300)
  agree=all(Lz.out(Lz.run(Lz.start,bits(n)))==ref[n] for n in range(1,300))
  st=Lz.run(Lz.start,[0,0]);seen={st};fr=[st];bad=0
  while fr and len(seen)<200000:
    x=fr.pop()
    if Lz.out(x): bad+=1;break
    for b in (0,1):
      y=Lz.step(x,b)
      if y not in seen: seen.add(y);fr.append(y)
  print(w,'automaton agrees with chain:',agree,'| states under n=0 mod 4:',len(seen),'| any c(4k)=1:',bool(bad),'closed:',not fr,flush=True)
