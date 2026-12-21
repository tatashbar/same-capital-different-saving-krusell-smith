from fractions import Fraction as Q
def Y(i,k):
    v=(Q('.99'),Q('1.01'))[i]**25 * k**9 * (1,Q(16,15))[i]**16
    s=10**12
    r,h=0,10*s
    while h-r>1:
        t=(h+r)//2
        if t**25*v.denominator <= s**25*v.numerator:r=t
        else:h=t
    assert Q(r,s)**25<=v<Q(h,s)**25
    return Q(r,s),Q(h,s)

def H(i,k):
    d=k-Q('36.23')
    return Q(230287+i*1855,1000)+Q(35527-i*37,10000)*d-Q(2679-i*8,100000)*d**2+Q(266-i,1000000)*d**3

def delta(i,k):
    p=Q('.95475')*(Q('.975')*k+Y(i,k)[0])-(Q('.9375'),Q('.9485'))[i]
    assert Q('36.23')<=p<=45
    total=-H(i,k)
    for j in [0,1]:
        yl,yh=Y(j,p)
        total+=Q(7 if i==j else 1,8)*(Q('.64')*yl+H(j,p))/(Q('.975')+Q('.36')*yh/p)
    return total

for i in [0,1]:
    assert Q('.95475')*(Q('.975')*45+Y(i,Q(45))[1])-(Q('.9375'),Q('.9485'))[i]<45
    d,k=min((delta(i,Q(j,100)),j) for j in range(3623,4501))
    print(i,k,'minimum knot margin (1e-8)',int(d*10**8))
    assert d>Q('0.0001')
