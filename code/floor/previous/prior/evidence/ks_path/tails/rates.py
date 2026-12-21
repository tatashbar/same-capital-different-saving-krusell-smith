from work import *

def assess(C,lev,L,H):
    n=C.shape[1]-1
    k=np.arange(n+1,dtype=np.int64)
    p=np.diff(np.hstack([np.zeros((4,1),dtype=np.int64),C]),axis=1)
    need(np.min(p)>=0 and np.min(C[:,-1])==Z)
    for i in (0,1):

        c=(p[2*i]*int(mass[2*i]*100)+p[2*i+1]*int(mass[2*i+1]*100))
        u=np.cumsum(c)
        print('cdf',i,*(rnd(Q(int(u[j*100-1]),100*Z)*10**6,True) for j in [1,2,3,5,7,10]),'mean',sum((100*Z-int(y)) for y in u)*100//Z,'top',10**6-rnd(Q(sum(max(0,90*Z-int(y)) for y in u)*100,Z*H)))
    out=[]
    for l,h,ls in zip(lev,lev[1:],L):
        if l>=H:break
        row=[]
        for i in (0,1):
            R,y=price(h,i)[0],price(l,i)[1]
            Y=output_bounds(l,i)[1]
            intercept=Q('.9964')*Y-Q('.03475')*l
            slope=Q('.9964')*alpha*Y/l-Q('.03475')
            bound=intercept+max(0,slope*(h-l))
            x=R*k//100
            for e in (0,1):
                j=2*i+e
                a=ls[j]
                X,Y=np.array(a.x),np.array(a.y)
                b=x+e*y
                id=np.searchsorted(X,b,side='right')-1
                need(np.max(id)<len(X)-1)
                den=X[id+1]-X[id]
                f=(b-X[id])
                g=Y[id+1]-Y[id]
                need(int(f.max())*int(g.max())<2**62)
                floor=Y[id]+f*g//den-(x+99)//100
                floor=np.maximum.accumulate(floor)
                acc=sum(int(u)*int(v) for u,v in zip(p[j],floor))
                bound-=mass[j]*Q(acc,Z*S)
            row.append(rnd(bound*10**6,True))
        out.append((l,h,*row))
    print('jumps',max(a for l,h,a,b in out),max(b for l,h,a,b in out))
    print('caps',*(max(h for l,h,a,b in out if j(a,b)>0)for j in (lambda a,b:a,lambda a,b:b)))
    return out
