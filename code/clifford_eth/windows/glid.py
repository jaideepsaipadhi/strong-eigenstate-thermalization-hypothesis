exec(open('/tmp/cl/zij.py').read().split("def ring_value_word")[0])
u=[{0,-2,-4,-6},{0,-2,-3,-6,-7,-8},{1,0,-2,-4,-6,-7},{-3,-4,-7,-8}]
def gl(q,shift=0):
  L=2*q;P=stim.PauliString(L)
  for comp,ex in enumerate(u):
    for e in ex:
      c=(e+8+shift)%q;qb=2*c+(comp%2)
      cur=P[qb];x,z=(cur in (1,2)),(cur in (2,3))
      if comp<2: x^=True
      else: z^=True
      P[qb]=(0 if not x and not z else (1 if x and not z else (2 if x and z else 3)))
  return P
for q in (16,32,64):
  L=2*q;Ui=build(L,2,ln);G=gl(q)
  c=Ui(G)
  tr=[gl(q,1),gl(q,-1)]
  print(q,'U G U^dag = +T G:',c==tr[0] or c==tr[1],'| = -T G:',c==-tr[0] or c==-tr[1])
  # sign sequence and orbit
  orb=[G];x=G;signs=[]
  for n in range(1,4*q+1):
    x=Ui(x);orb.append(x)
  per=[n for n in range(1,4*q+1) if orb[n]==G or orb[n]==-G][:2]
  print('   period candidates',per,'U^{per}G = ',['+' if orb[p]==G else '-' for p in per])
