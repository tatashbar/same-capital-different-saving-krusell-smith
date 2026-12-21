from result import *
sys.path.insert(0,'../mid_bridge')
from floor import floor as next_floor
def phi(i,k):
    cs=[[3309559,5439046,0,0],[8349515,0,0,246237]][i]
    return sum(Q(c,10**9)*max(0,40+t-k)**2 for t,c in enumerate(cs))
C=[0,0]
for h,j,r in rows:
    l=Q(h,50);u=Q(h+1,50);q=next_floor(l,j)
    a=ln(u)+Q(127075521,10**8)*Q(r,10**10)+(7*phi(j,q)+phi(1-j,q))/8-phi(j,u)
    C[j]=max(a,C[j])
print('quadratic log bound',*[rnd(c*10**9,True) for c in C],rnd(sum(C)*500000,True))
need(sum(C)/2<Q('3.701534'))
