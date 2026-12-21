"""Common final duration for the two extreme perturbations in now_loss."""
from pathlib import Path
import sys
root=Path(__file__).resolve().parent.parent/'now_loss'
sys.path.insert(0,str(root))
from header import B,S,Q,check,d,z
plan=[list(map(int,line.split())) for line in (root/'witness.txt').read_text().splitlines()]
def image(i,n,x,b):
    row=plan[2*min(n-1,5)+i]
    # Increasing map, so enclose by evaluating both endpoints separately.
    def value(k):
        j,r=divmod(k-3598*S//1000,S//500)
        check(0<=j<77)
        e=Q(row[j],10**9)+Q((row[j+1]-row[j])*r,10**9*(S//500))
        a=B.raw(k,k)
        return a+d[i]*(z[i]-a)+B(e)+b
    return B.raw(value(x.l).l,value(x.u).u)
I=[(Q('3.64'),Q('3.70')),(Q('3.65'),Q('3.71'))]
for i in (0,1):
    rows=[]
    for b in (B(0),B('.000086')):
        x,y=map(B,I[1-i]); pairs=[]
        for n in range(1,61):
            x=image(i,n,x,b);y=image(i,n,y,b)
            pairs.append((x.u,y.l))
        rows.append(pairs)
    intervals=[(max(l,o),min(u,p)) for (l,u),(o,p) in zip(*rows)]
    left,right=[t*S for t in I[i]]
    for l,u in sorted(intervals):
        if l<=left:left=max(left,u)
    check(left>=right)
    print(i,left,right)
