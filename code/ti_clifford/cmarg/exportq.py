import sys
exec(open('tableau.py').read().split("for code in codes:")[0])
code=codes[0];L=Ls[0]
cv=int(code,16);cells=[0]*L;w=0
while cv>>(4*w): cells[w]=(cv>>(4*w))&15;w+=1
cur,sg=cells,1;out=[]
while True:
    x,z=to_int(cur);out.append((x,z,sg));cur,sg=apply(cur,sg,L)
    if to_int(cur)==to_int(cells) and sg==1: break
print(L,len(out))
for x,z,s in out: print(x,z,s)
