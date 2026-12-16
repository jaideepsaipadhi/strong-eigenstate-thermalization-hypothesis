exec(open('insp.py').read().split("for m in (1,2,4,8,3,15):")[0])
src=open('red.py').read();src=src[src.index('def tdiv'):src.index('res=defaultdict(Counter)')]
exec(src)
v=vec(Q,[((0,1),(0,0))]);w=v
for n in range(8):
  e=[j for j in range(-80,81) if Q.form([(a<<j) if j>=0 else (a>>-j) for a in v],w)]
  print('n',n,'support of B_n:',e[:14]); w=Q.step(w)
print('quad factor deg<=6:',has_quad(chi,deg=6))
