exec(open('/tmp/cl/hunt2.py').read().split("tag=sys.argv[1]")[0])
T0=time.time();lay=None
while time.time()-T0<40:
  l=[(stim.Tableau.random(2),i%2) for i in range(6)]
  if scan_window(l,6)>=6: lay=l;break
print('found depth-6 survivor' if lay else 'none',f'{time.time()-T0:.0f}s',flush=True)
C=Circuit(2,lay);v=[[1,0,0,0]];Lz=Lazy(C,v)
t1=time.time();hit=None
for b in (2,4,8,16,32,64):
  for kind in ('geom','rep'):
    for c in range(1,1500):
      if time.time()-t1>65: break
      if family_clique(Lz,c,b,kind): hit=(kind,b,c);break
    if hit: break
  if hit: break
print('X0 extended clique search (b<=64, c<1500):',hit,f'{time.time()-t1:.0f}s; automaton states touched {len(Lz.memo)}')
