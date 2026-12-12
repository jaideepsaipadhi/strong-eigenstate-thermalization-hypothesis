exec(open('/tmp/cl/g6.py').read().split("which=sys.argv")[0])
import pickle,glob,time
raw=pickle.load(open(glob.glob('/tmp/cl/cand_b_4_*.pkl')[0],'rb'))
lay=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
C=Circuit(2,lay);V={}
for s0,w,v in strings_gap(2,6):
  if s0==1 and w in('XIYYZY','YXIYYZ'): V[w]=v
La,Lb=Lazy(C,V['XIYYZY']),Lazy(C,V['YXIYYZ'])
st=(La.start,Lb.start);seen={st};fr=[st];T=time.time();bad=False
while fr and len(seen)<600000 and time.time()-T<200:
  a,b=fr.pop()
  if La.out(a)!=Lb.out(b): bad=True;break
  for d in (0,1):
    n=(La.step(a,d),Lb.step(b,d))
    if n not in seen: seen.add(n);fr.append(n)
print('pairs',len(seen),'mismatch',bad,'closed',not fr,f'{time.time()-T:.0f}s')
