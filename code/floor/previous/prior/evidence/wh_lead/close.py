from variance import *
F=Q('4.42984')
h=Q(3,10**10)
def M(z):return Q('3.66360')+Q('.91')*(z-Q('3.740'))
def caps(tag,z,alpha,variance,target):
    z,alpha,variance,target=map(Q,[z,alpha,variance,target])
    base,B,G={'768':('3.768','3.600952','3.766319'),'765':('3.765','3.601038','3.768426')}[tag]
    d=max(0,Q(base)-z)*Q('.039')
    need(alpha>h and Q('.991')*alpha**2+((s+d)/b0)**2/14<(alpha-h)**2)
    A=(Q(B)+Q(G))/2+84*alpha**2
    gap=target-A-F*(variance+(target-Q('3.693'))**2)
    need(2*F*(Q('3.755')-Q('3.693'))<1 and gap>0)
    print('threshold',z,'mean comparison target',target,'margin billionths',int(gap*10**9))
caps('768','3.768','.00415','.000859',M(Q('3.768')))
caps('768','3.76789','.00450','.000803',M(Q('3.76789')))
caps('765','3.765','.00415','.000803','3.689783')
need(Q('31.3')+Q('.144')*26>35)
def smaller(z,b,g):
    return z-(U(z,b,g)+Q('.000026'))/kappa(b,g)
for j in ['.034','.036']:
    b=Q(j)
    for z in ['3.765','3.76789']:
        need(smaller(Q(z),b,Q('.039'))>Q('3.689783'))
need(smaller(Q('3.76666'),Q('.035'),Q('.038'))>Q('3.689783'))
print('Slope-specific checks passed')
