from better import *
factor=Q(int(Path('pot.txt').read_text().split()[0]),10**8)
rows=[list(map(int,l.split())) for l in Path('out').read_text().splitlines()]
for i in (0,1):
    need(price(Q("50.9"),i)[0]>100300000 and price(Q("50.9"),i,True)[1]<300000000 and price(36,i,True)[0]<102000000)
need(len(rows)==1468)
for slope in [0,1]:
    C=[]
    for i in (0,1):
        combos=[]
        for h,j,r in rows:
            if j!=i:continue
            x=Q(h+1,50)
            val=(x if slope else ln(x))+(40 if slope else 1)*factor*Q(r,10**10)
            combos.append((val,h))
        c,k=max(combos);print(i,rnd(c*10**6,True),k);C.append(c)
    print('mean',rnd(sum(C)*500000,True))
