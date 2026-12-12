exec(open('/tmp/cl/zij.py').read().split("for q in (8,16,32,64):")[0])
for q in (8,16,32,64,128):
  L=2*q;Ui=build(L,2,ln);O=stim.PauliString(L)
  for i,c in enumerate('IXXZXIX'):
    if c!='I': O[i]=c
  c=O
  for _ in range(2*q): c=Ui(c)
  X=O*c
  print(q,'cells: U X U^dag == X:',Ui(X)==X,' == -X:',Ui(X)==-X)
