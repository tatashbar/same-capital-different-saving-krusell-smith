from check import *
def rate(k,j,up=False):return Q(price(k,j,up)[0],S)
def pay(k,j,up=False):return Q(price(k,j,up)[1],S)
def earn(k,j,up=False):return (1-alpha)*output_bounds(Q(k),j)[up]
def tests2():
    # A stationary predecessor of m is bad when m<42.2.
    # Bound increments (ell-m), f_B(m)-m and f_G(m)-m using (1).
    from functools import lru_cache
    @lru_cache(None)
    def price_data(x):
        r,s=[beta*rate(x,j) for j in (0,1)]
        n,t=[F(x,j,True)-x for j in (0,1)]
        return r,s,n,t
    peak=[Q(0)]*4
    for i in range(36230,42200):
        a,b=Q(i,1000),Q(i+1,1000)
        r,s,n,t=price_data(b)
        slack=(7*n/r+t/s)/8-(F(a,0,0)-a)
        up=8*slack*beta*rate(a,1,1)
        g=max(Q(0),Q('.95475')*F(a,1,0)-Q('.9485')-b)
        gap=slack-g/(8*beta*rate(a,1,1))
        peak[0]=max(peak[0],up);peak[1]=max(peak[1],gap)
        if i<37398:
            peak[2]=max(peak[2],up);peak[3]=max(peak[3],gap)
        if i<37385:need(b+gap<Q('37.397'))
    print('Coarse and refined increments x 1e6',*[rnd(x*10**6,1) for x in peak])
    need(all(x<Q(y) for x,y in zip(peak,('.30','.04','.226','.009'))))
    # p_i(K)-K is concave. The maximum loss is at one endpoint.
    for j,w in enumerate(('.276','.053')):
        for k in (m0,M0):
            need(Q('.95475')*F(k,j,0)-Q(['.9375','.9485'][j])-k>=-Q(w))
    # Bound the derivative of present values for a nonexpansive forecast.
    mx=0
    for i in range(3623,4365):
        a,b=Q(i,100),Q(i+1,100)
        for j in (0,1):
            w=earn(b,j,1)
            r=rate(b,j)
            mx=max(mx,(alpha*w+(w+330)*Q('.64')*(rate(a,j,1)-d)/r)/a/(r-1))
    print('Lipschitz coefficient x 1e6',rnd(mx*10**6,1))
    need(mx<=26)
    need(Q('.012')*36**2>4*alpha*(1-alpha)+334*Q('.64')*Q('1.64')*Q('.039'))
    # The reflected good floor never needs to cross the center.
    for j in (0,1):
        k=Q('42.3')
        need(Q('.95475')*F(k,j,1)-Q(['.9375','.9485'][j])<k and Q('.95475')*rate(k,j,1)<1)
if __name__=='__main__': tests2()
