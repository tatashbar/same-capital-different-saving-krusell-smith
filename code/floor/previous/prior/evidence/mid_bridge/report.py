from bridge import *
r=[]
for f in sorted(Path('.').glob('pot*.txt')):
    obj,L,A,N=cert(f)
    print(f,N,rnd(L*D),rnd(A*D),flush=True)
    r.append((obj,L,A))
def upper(o,x):
    return min(a+l*x for j,l,a in r if j==o)
for x in map(Q, ['3.698436','3.69962','3.701534','3.704','3.705587','3.710060','3.73056']):
    k=upper('K',x)
    old=upper('O',x)
    new=upper('N',x)
    mean1=Q('.000895')*(k-39)-Q('.0002095')
    mean2=(Q('1546.017')+Q('818.708244')*(k-Q('41.1')))/10**6
    def rel(a):
        need(a>0)
        return a-a*a/2+a**3/6
    print('log in millionths',rnd(x*10**6),'K in millionths',rnd(k*10**6,True))
    print('old/new via mean, old/new log, old/new relative in thousandths of ppm')
    print(*[rnd(a*10**9,True) for a in (mean1,mean2,old,new,rel(old),rel(new))])
    if x==Q('3.710060'):
        need(k<Q('41.019887') and old<Q('.001375') and new<Q('.001347'))
print('EX sufficient to give log MAE <1000 ppm, downward')
for o in ('N','O'):
    print(o,max(rnd((Q('.001')-a)*10**9/l) for j,l,a in r if j==o))
