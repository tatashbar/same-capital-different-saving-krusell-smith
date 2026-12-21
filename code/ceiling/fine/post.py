from itertools import product
def rows(filename):
    with open(filename) as records:
        for row in records:
            yield list(map(int,row.split()))
keys=product(range(1811,2100),(-10,-5,0,5,10,25),range(1,9),range(2))
width=improved=count=0
with open('upper.txt','w') as out:
    for old,raw,(h,t,a,i) in zip(rows('joint.txt'),rows('zero.txt'),keys,strict=True):
        assert len(old)==len(raw)==8 and old[:4]==raw[:4]==[h,i,t,a]
        assert raw[5:]==[-10**13]*3
        count+=1
        if raw[4]+23250+4500*a<old[4]:
            old[4]=raw[4]+23250+4500*a
            improved+=1
        w=max(old[4:])-min(old[4:])
        assert w<10**8
        width=max(width,w)
        print(*old,file=out)
print('Joint 00 refinement',count,'rows, improvements',improved,'largest range in 1e-10 units',width)
