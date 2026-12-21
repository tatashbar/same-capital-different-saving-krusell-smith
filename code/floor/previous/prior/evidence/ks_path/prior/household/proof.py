"""Exact bounds for a bad fixed point below the critical stock. Run with Python 3.10+."""
from check import *
from bisect import bisect_right

def rate(k,j,up=False):return Q(price(k,j,up)[0],S)
def pay(k,j,up=False):return Q(price(k,j,up)[1],S)
def earn(k,j,up=False):return (1-alpha)*output_bounds(Q(k),j)[up]
def curves(cap,z,cut):
    with open('t'+str(cap)) as f:
        n,d,g=map(int,f.readline().split())
        a=list(map(int,f.readline().split()))
        allc=[list(map(int,l.split())) for l in f]
    need(len(a)==n and len(allc)==4*(d+1) and all(len(t)==n for t in allc))
    h=[H(z,j,cap) for j in range(d+1)]
    j=bisect_right(h,cut)-1
    need(0<=j<d)
    r=(cut-h[j])/(h[j+1]-h[j])
    out=[]
    for e in range(2):
        v=allc[(2*z+e)*(d+1):(2*z+e+1)*(d+1)]
        L=[min([rnd((1-r)*row[j]+r*row[j+1]),*row[j+1:]]) for row in zip(*v)]
        need(all(0<=cx<=x for x,cx in zip(a,L)))
        out.append(L)
    return a,out
def interp(a,L,x):
    i=bisect_right(a,x)-1
    if i==len(a)-1:return L[i]+(x-a[i])//100
    return L[i]+(L[i+1]-L[i])*(x-a[i])//(a[i+1]-a[i])
def bounds(cap,z,cut):
    a,c=curves(cap,z,cut)
    if z:
        grid=range(4220,4350);n=1600;den=8
    else:
        grid=range(3623,3740);n=80;den=1
    # X-C(X) is nondecreasing for the true policy. Evaluate at an upper cash input.
    X=[[0]*(n+1) for _ in range(2)]
    for m in grid:
        r=price(Q(m,100),z,True)[0];w=price(Q(m+1,100),z,True)[1]
        if z:need(99*r<100*S)
        for e in range(2):
            for i in range(n+1):
                x=(r*i+den-1)//den+w*e
                X[e][i]=max(X[e][i],x-interp(a,c[e],x))
    if not z:
        need(rate('37.4',0)>1)
        v=Q(interp(a,c[0],80*S),S)-Q('.8')
        need(beta*pay(m0,0)+v-Q('2.903')>2)
        print("Gap floor millionths",rnd((beta*pay(m0,0)+v-Q("2.903"))*10**6))
        print('Unemployed residual at cash 80, floor in millionths',rnd(v*10**6))
    return [[Q(x,S) for x in row] for row in X]
def bad():
    g=bounds(290,0,Q("256"))
    print("Asset 80 saving increments in billionths, U E",*[rnd((row[-1]-80)*10**9,True) for row in g])
    T=[[Q(3,5),Q(2,5)],[Q(2,45),Q(43,45)]]
    q=[Q(int(v),10**7) for v in Path('Vbad').read_text().split()]
    need(len(q)==166)
    vals=[q[:81],q[81:162]];m=q[162:164];B=q[164]
    need(B>0 and min(q)>=0)
    def V(e,x):
        if x>=80:return vals[e][80]+m[e]*(x-80)+B*(x-80)**2
        j=int(x)
        return vals[e][j]+(x-j)*(vals[e][j+1]-vals[e][j])
    def drift(e,x,y):
        return x+sum(T[e][j]*V(j,y) for j in range(2))-V(e,x)
    mx=Q(0)
    for e,dlt in enumerate([Q(-2),Q('.177')]):
        v=vals[e]
        slopes=[y-x for x,y in zip(v,v[1:])]+[m[e]]
        need(min(slopes)>=0 and slopes==sorted(slopes))
        for i,y in enumerate(g[e]):mx=max(mx,drift(e,Q(i),y))
        need(g[e][-1]-80<=dlt)
        for i in range(17):
            a=80+Q(i,8)
            mx=max(mx,drift(e,a,a+dlt)+B/256)
        need(1+2*B*dlt+sum(q*x for q,x in zip(T[e],m))-m[e]<=0)
    print('Bad drift upper bound, millionths',rnd(mx*10**6,True))
    need(mx<36)
def sharpen():
    vals=[]
    for n in range(36230,37398):
        a,b=Q(n,1000),Q(n+1,1000)
        vals.append(99*pay(a,0)-Q('.3')+100*max(0,beta*rate(b,0)-1)*a)
    need(min(vals)>Q("256.06783"))
    print("Sharpened H_B floor at b, millionths",rnd(min(vals)*10**6))
steps=[(330, 295, 1964367, 2094790, 17061365, 26600484),
       (310, 285, 2166494, 859645, 17372808, 24169010),
       (300, 280, 2334059, 0, 17795560, 22702848),
       (290, 275, 2593592, 0, 19797205, 25098220)]
def good(row):
    cap,cut,B,d,l,w=row
    B,d,l,w=[Q(u,10**6) for u in (B,d,l,w)]
    need(min(B,d,l)>=0)
    g=bounds(cap,1,Q(cut))
    T=[[Q(1,3),Q(2,3)],[Q(1,36),Q(35,36)]]
    def V(i,x):return B*x*x+(l if i else d)*x+i*w
    mx=Q(0);tail=Q(1)
    for e in range(2):
        for i,y in enumerate(g[e]):
            a=Q(i,8)
            drift=a+sum(T[e][j]*V(j,y) for j in range(2))-V(e,a)
            mx=max(mx,drift+B/256)
        tail=min(tail,-1-2*B*(g[e][-1]-200)-(l-d)*(T[e][1]-e))
    need(tail>0 and mx<42)
    print('Good drift and negative tail margin, millionths',cap,cut,rnd(mx*10**6,True),rnd(tail*10**6))
if __name__=='__main__':
    sharpen()
    for row in steps:
        need(check(row[0])==0)
        good(row)
    bad()
    print('All finite checks passed.')
