"""Exact bounds for the two extremal stocks. Run with Python 3.10+."""
from check import *
from functools import lru_cache
from bisect import bisect_right

# Current cap, cutoff for the good endpoint, and good drift coefficients times 1e6.
steps=[(330,304,1959399,14949055,17598197),
       (310,294,1845925,14087426,16212282),
       (300,285,2152837,16433205,19780703),
       (290,280,2178307,16632527,19959927)]
caps=[t[0] for t in steps]+[285]
def rate(k,j,up=False):return Q(price(k,j,up)[0],S)
def pay(k,j,up=False):return Q(price(k,j,up)[1],S)
def earn(k,j,up=False):return (1-alpha)*output_bounds(Q(k),j)[up]
def tests():
    need(D==11520 and W==[[6048,4032,360,1080],[448,9632,24,1416],[1080,360,3360,6720],[105,1335,280,9800]])
    T=[[Q(7 if i==j else 1,8) for j in range(2)] for i in range(2)]
    top=[Q(330),Q('328.55')]
    dif=[Q(3),Q('1.8')]
    for i in range(2):
        need(rate(M0,i)>1 and pay(M0,i,1)<Q('2.75'))
        need(rate(m0,i,1)-d<Q('.039') and earn(M0,i,1)<4)
        need(top[i]>=sum(T[i][j]*(top[j]+earn(M0,j,1))/rate(M0,j) for j in range(2)))
        need(dif[i]>=sum((P[2*i][2*j]-P[2*i+1][2*j])*(dif[j]+Q('2.75')) for j in range(2)))
        for j in range(2):need(P[2*i][2*j]>P[2*i+1][2*j])
    need((4*alpha*(1-alpha)+334*Q('.64')*Q('1.64')*Q('.039'))/36**2<Q('.012'))
    lowerB=[];lowerG=[]
    for n in range(36230,37398):
        a,b=Q(n,1000),Q(n+1,1000)
        h=99*pay(a,0)-Q('.3')
        # r_G [(8-7/r_B)h - 7w_B/r_B] - w_G
        l=(8-7/rate(b,0))*h-7*earn(b,0,1)/rate(b,0)
        need(l>0)
        lowerB.append(h);lowerG.append(l*rate(b,1)-earn(b,1,1))
    need(min(lowerB)>=Q('253.48') and min(lowerB)>=lower[0]+Q('3.9') and min(lowerG)>=lower[1]+Q('3.9'))
    print('Minimum lower bounds, rounded down in millionths',rnd(min(lowerB)*10**6),rnd(min(lowerG)*10**6))
    for t,(_,cut,*_) in enumerate(steps):
        vals=[]
        for n in range(4220,4350):
            a,b=Q(n,100),Q(n+1,100)
            r=rate(a,1,1)
            l=(8-7/r)*cut-7*earn(a,1)/r
            need(l>0)
            vals.append(max(cut,l*rate(a,0,1)-earn(a,0))+Q('3.9'))
        print('Good cutoff',cut,'implies global cap below',caps[t+1], 'upper millionths',rnd(max(vals)*10**6,True))
        need(max(vals)<caps[t+1])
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
        need(beta*pay(m0,0)+v-Q('2.853')>2)
        print('Unemployed residual at cash 80, floor in millionths',rnd(v*10**6))
    return [[Q(x,S) for x in row] for row in X]
def good(t):
    cap,cut,B,l,w=steps[t]
    B,l,w=[Q(u,10**6) for u in (B,l,w)]
    g=bounds(cap,1,Q(cut))
    T=[[Q(1,3),Q(2,3)],[Q(1,36),Q(35,36)]]
    def V(i,x):return B*x*x+i*(l*x+w)
    mx=Q(0)
    for e in range(2):
        for i,y in enumerate(g[e]):
            a=Q(i,8)
            drift=a+sum(T[e][j]*V(j,y) for j in range(2))-V(e,a)
            mx=max(mx,drift+B/256)
        need(1+2*B*(g[e][-1]-200)+l*(T[e][1]-e)<=0)
    print('Good drift upper bound, millionths',rnd(mx*10**6,True))
    need(mx<42)
def bad():
    g=bounds(285,0,Q('253.48'))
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
if __name__=='__main__':
    tests()
    for cap in caps:need(check(cap)==0)
    for t in range(len(steps)):good(t)
    bad()
    print('All finite checks passed.')
