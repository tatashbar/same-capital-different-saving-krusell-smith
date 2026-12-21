"""A correction using the unconditional upper bound for stationary mean log stock."""
from verify import *
check_derivative()
for Z,A,p0 in [('3.814','3.73056','.005899'),('3.800','3.71741','.005838')]:
    Z,A,p0=map(Q,(Z,A,p0))
    print('Z in thousandths',Z*1000)
    v=Q(-1)
    for j in range(34,37):
        b=Q(j,1000)
        p=p0+Q('.09')*(b-Q('.034'))
        for h in range(37,40):
            g=Q(h,1000)
            q=-Q('.000650')+Q(".2")*(Q(".036")-b)+Q(".12")*(g-Q(".037"))
            D=b+g+6*b*g
            check(p*(1+3*g)<(Z-A)*D)
            m=Z-p*(1+6*g)/D
            f=max(upper(Q(n,400),p,g,b,0,Z)-q*(Q(n,400)-m) for n in range(1432,1577))
            v=max(v,f)
    check(Q("2.2")+Q(".09")*Q("1.24")/Q(".078")<Q("3.7"))
    check(2*Q("1.24")*Q("3.7")/Q(".078")<118)
    check(Q(".4")*Q("3.7")+Q(".00065")*118<Q("1.6"))
    err=Q('.11')/(8*400**2)+Q('9.8')/(8*1000**2)
    print('Margin in billionths, rounded down',(-v-err)*10**9//1)
    check(v+err<-Q(43,10**6))
    check(7*Q('.167')**2+Q('.910')**2+Q('1.206')**2+7*Q('.199')**2<16*Q('.42')**2)
