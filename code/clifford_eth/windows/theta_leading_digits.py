exec(open('tmth.py').read().split('t=lambda')[0])
def lead(x,pat):  # leading digits of x start with pat
  b=bin(x)[2:]; return b.startswith(pat)
for pat in ('10','11','100'):
  for a in range(5,11):
    P=2**a; c=[0]+[int(lead(d,pat) or lead(P-d,pat)) for d in range(1,P)]
    print(pat,a,round(theta(c)/P,4),flush=True)
