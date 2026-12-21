from work import *
def bands(out,H):
    err=[]
    for l,h,d,e in out:
        for i,g in enumerate((d,e)):
            for k in (l,h):
                lower=pp(k,i)
                upper=k+Q(g,10**6)
                need(upper>=lower>0)
                err.append(((upper-lower)/(upper+lower),k,i,l,h))
    for hi in [42,45,50,H]:
        e,k,i,l,h=max(q for q in err if q[4]<=hi)
        print('relative error ppm',hi,rnd(e*10**6,True),'at',k,i,l,h)
