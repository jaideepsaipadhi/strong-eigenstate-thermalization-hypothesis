import os
exec(open('/tmp/cl/alpha2.py').read().split("for spec in os.environ")[0])
T,Dd=ringD('XX',0,64);S=alpha(T,Dd)
print('T',T,'S',S)
print('S mod 3 residues:',sorted(set(s%3 for s in S)),'| D on multiples of 3 within [0,T): anticommuting 3k:',[n for n in range(0,T,3) if Dd[n]][:20])
