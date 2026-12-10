import sys;sys.argv=['x','1.1','1','1']
src=open('excl.py').read().split('var={}')[0];exec(src)
def width(k):return k[-1][0]-k[0][0]+1
for name,q in [('X0',op(0,'X')),('Z0',op(0,'Z')),('Y0',op(0,'Y')),('X0Y1',mul(op(0,'X'),op(1,'Y'))),('Z0Z1',mul(op(0,'Z'),op(1,'Z')))]:
    A=q
    for t in range(1,5):
        A=ev(A,tau1)
        pos=sorted(set((k[0][0],k[-1][0]) for k in A if width(k)<=3))
        print(name,'t=%d terms=%d; (min,max) site ranges of components of width<=3:'%(t,len(A)),pos)
