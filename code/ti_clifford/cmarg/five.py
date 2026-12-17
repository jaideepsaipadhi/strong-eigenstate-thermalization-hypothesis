import sys,random
exec(open('tableau.py').read().split("for code in codes:")[0])
random.seed(1)
for L,s in [(16,8),(32,16),(64,32),(128,64)]:
  res=[]
  for trial in range(6):
    w=random.randint(1,4);cells=[0]*L
    for c in range(w): cells[c]=random.randint(0,15)
    if not any(cells): continue
    acc=(*to_int(cells),1);ph=0;cur,sg=cells,1
    for j in range(4):
        for _ in range(s): cur,sg=apply(cur,sg,L) if False else (cur,sg)
        # apply s steps
    cur,sg=cells,1;acc=(*to_int(cells),1);ph=0
    for j in range(4):
        for _ in range(s): cur,sg=apply(cur,sg,L)
        k,acc=pmul(acc,(*to_int(cur),sg));ph=(ph+k)%4
    for _ in range(s): cur,sg=apply(cur,sg,L)
    back=(to_int(cur)==to_int(cells),sg)
    res.append((acc[0]==0 and acc[1]==0, acc[2]*(1 if ph==0 else -1 if ph==2 else 99), back))
  print(L,"steps",s,res)
