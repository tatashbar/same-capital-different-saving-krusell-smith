"""Independent integer and rational checks for the shorter finite test."""
from fractions import Fraction as Q
from math import comb

def need(condition):
    if not condition:
        raise ArithmeticError("failed inequality")

def lower_root(x):
    """Lower bound on x**(1/25) to 12 decimal places."""
    scale=10**12
    lo,hi=0,10*scale
    while hi-lo>1:
        m=(lo+hi)//2
        if m**25*x.denominator<=scale**25*x.numerator:lo=m
        else:hi=m
    need(Q(lo,scale)**25<=x<Q(lo+1,scale)**25)
    return Q(lo,scale)

beta=Q(99,100)
def output(k,i=0):
    k=Q(k)
    z,h=[(beta,1),(Q('1.01'),Q(16,15))][i]
    return lower_root(z**25*h**16*k**9)
def wage(k):return Q(32,45)*output(k)
def R(k):return Q('.975')+Q('.36')*output(k)/Q(k)
w=Q('1.00004')
need(Q('37.306')>w*Q('37.304'))
for a,b in [('36.80','36.85'),('37.26','37.262'),('37.306','37.3075')]:
    need(w*Q(a)<Q(b))
need(Q('36.80')>w*Q('36.75') and Q('37.26')>w*Q('37.25'))
need(Q('37.304')>Q('37.22') and Q('42.19')>w*Q('42.08'))
need(Q(43,45)**15>Q(1,2))
need(Q(1,10)*Q(3,5)+Q(9,10)*Q(2,45)==Q(1,10))
need(Q('278.242')+Q(2000)/Q('1.006')**2000<280)
need(Q(2000)/Q('1.006')**2000<Q('.02'))
n=54000
for l,h,pv,d,a in [('36.23','36.85','248.850014',12500,'.005'),
                   ('36.75','37.262','254.530507',12500,'.005'),
                   ('37.25','37.3075','254.530507',18750,'.0175')]:
    gain=(99*wage(l)-Q(pv)-Q('.02'))/100
    rho=beta*R(h)
    need(gain>Q(a) and rho>1+Q(1,d))
    # The first 20 terms of the binomial expansion suffice.
    excess=Q(a)*d*sum(Q(comb(n,j),d**j) for j in range(1,20))-Q('.28')*d
    need(excess>200)
    print('stock through',h,'gain in millionths down',gain*10**6//1,
          'return excess in billionths down',(rho-1)*10**9//1,
          'cohort buffer down',excess//1)
need(sum(Q(comb(13000,j),18750**j) for j in range(10))>2)
need(Q('.9')*200>51)
need(n==15*3600)
need(110000+1000+max(10**7,n+3600*13000,9501)+2000+2<47000000)
need(Q('34.290828')+Q('.050595')*Q('43.55')<Q('37.304'))
print('Cohort and time budget passed')

def logs(x):
    x=Q(x);need(x>0)
    r=0
    while x>=2:
        x/=2;r+=1
    while x<1:
        x*=2;r-=1
    def bound(z):
        t=(z-1)/(z+1)
        need(0<=t<=Q(1,3))
        return 2*sum(t**(2*k+1)/(2*k+1) for k in range(20))
    err=(abs(r)+1)*2*Q(1,3)**41/(41*(1-Q(1,9)))
    mid=bound(x)+r*bound(Q(2))
    return mid-err,mid+err
def exponent(H,m):
    # -log10(10**-6 sqrt((7/8)**H 8**-2002 / H))
    def z(i):return H*logs(Q(8,7))[i]+2002*logs(8)[i]+logs(H)[i]
    low=6+z(0)/(2*logs(10)[1]); high=6+z(1)/(2*logs(10)[0])
    need(low>m-1 and high<m)
    need(low*1000//1==high*1000//1)
    print('H',H,'negative log10 RMSE floor times 1000 down',low*1000//1)
exponent(260000000,7539868)
exponent(47000000,1363725)
