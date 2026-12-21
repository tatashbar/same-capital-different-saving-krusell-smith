from rates import *
from errors import bands
def iterate():
    lev,L=build()
    H=Q('53')
    bounds=[(Q(36),H,890000,890000)]
    for t in range(3):
        print('current',H,flush=True)
        M=transfer(H,bounds); C=cdf(M)
        bounds=assess(C,lev,L,H)
        bands(bounds,H)
        nextH=max(h+Q(max(a,b),10**6) for l,h,a,b in bounds if max(a,b)>=0)
        H=min(H,Q(rnd(nextH*4,True),4))
iterate()
