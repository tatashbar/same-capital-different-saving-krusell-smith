from build import *
slope=Q('.000895')
c=[Q('.002517'),-Q('.002936')]
for i in (0,1):
    margin=Q(1)
    for t in range(1800,2546):
        k=Q(t,50)
        x=1-pp(k,i)/k
        need(abs(x)<Q('.02'))
        g=x+x*x/(2*(1-abs(x)))
        margin=min(margin,c[i]+slope*(k-39)-g)
    e=Q('.0016')*Q('.02')**2/8
    need(margin>e)
    print('regime',i,'slack after interpolation in billionths',rnd((margin-e)*10**9))
print('minimum stationary mean',39-sum(c)/2/slope)
for k in ('39.3','39.5','40','40.35'):
    print('mean',k,'error ppm',(sum(c)/2+slope*(Q(k)-39))*10**6)
