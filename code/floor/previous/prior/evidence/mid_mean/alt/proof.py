from result import *
sys.path.insert(0,'../../mid_bridge')
from floor import floor as next_floor
w,*cs=map(int,Path('curve.txt').read_text().split())
need(w>0 and len(cs)==24 and min(cs)>=0)
def phi(i,k):
    return sum(Q(c,10**9)*max(0,t-k)**2 for t,c in enumerate(cs[12*i:12*i+12],37))
C=[0,0]
for h,j,r in rows:
    l=Q(h,50);u=Q(h+1,50);q=next_floor(l,j)
    a=ln(u)+Q(w,10**9)*Q(r,10**10)+(7*phi(j,q)+phi(1-j,q))/8-phi(j,u)
    C[j]=max(a,C[j])
print('quadratic log bound',*[rnd(c*10**9,True) for c in C],rnd(sum(C)*500000,True))
