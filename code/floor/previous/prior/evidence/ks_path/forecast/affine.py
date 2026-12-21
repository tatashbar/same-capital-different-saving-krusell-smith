from build import *
import csv
with open('forecast.csv') as f:
    r=csv.reader(f); next(r)
    data=[list(map(int,z)) for z in r]
need([row[:2] for row in data]==[[i,i+1] for i in range(1800,2545)])
es=[]
for i,(a,b) in enumerate([(Q('1.32703'),Q('.967818')),(Q('1.46314'),Q('.969074'))]):
    best=Q(0)
    for x,y,d,e in data:
        for v in (x,y):
            k=Q(v,50)
            lower=pp(k,i)-Q('0.0000001')
            upper=k+Q([d,e][i],10**6)
            pred=a+b*k
            need(upper>=lower>0 and pred>0)
            best=max(best,pred/lower-1,1-pred/upper)
    print('regime',i,'affine error ppm rounded up',rnd(best*10**6,True))
    es.append(best)
s=sum(x*x for x in es)/2
rm=0
while Q(rm,10**6)**2<s:rm+=1
print('stationary RMS relative error ppm rounded up',rm)
