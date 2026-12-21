"""Supplement to proof.py. Run after verifying t300."""
from proof import *
def enhanced():
    g=bounds_no_tail()
    T=[[Q(3,5),Q(2,5)],[Q(2,45),Q(43,45)]]
    q=[Q(int(v),10**7) for v in Path('V300').read_text().split()]
    need(len(q)==166)
    vals=[q[:81],q[81:162]];m=q[162:164];B=q[164]
    need(B>0 and min(q)>=0)
    def V(e,x):
        if x>=80:return vals[e][80]+m[e]*(x-80)+B*(x-80)**2
        j=int(x)
        return vals[e][j]+(x-j)*(vals[e][j+1]-vals[e][j])
    def drift(e,x,y):
        return x+sum(T[e][j]*V(j,y) for j in range(2))-V(e,x)
    mx=Q(0);tail=Q(1)
    for e,dlt in enumerate([Q('-2.2'),Q('.179')]):
        v=vals[e]
        slopes=[y-x for x,y in zip(v,v[1:])]+[m[e]]
        need(min(slopes)>=0 and slopes==sorted(slopes))
        for i,y in enumerate(g[e]):mx=max(mx,drift(e,Q(i),y))
        need(g[e][-1]-80<=dlt)
        for i in range(19):
            a=80+Q(i,8)
            mx=max(mx,drift(e,a,a+dlt)+B/256)
        tail=min(tail,-1-2*B*dlt-sum(q*x for q,x in zip(T[e],m))+m[e])
    print('Bad drift upper bound, negative slope margin, millionths',rnd(mx*10**6,True),rnd(tail*10**6))
    need(mx<36 and tail>0)
def bounds_no_tail():
    vals=[]
    for k in range(256,300):
        a,c=curves(300,0,Q(k))
        v=Q(interp(a,c[0],80*S),S)-Q('.8')
        vals.append(beta*pay(m0,0)+v-Q(k+1,100)-Q('.003'))
    print('Asset 80 gap floor millionths',rnd(min(vals)*10**6))
    need(min(vals)>Q('2.2'))
    a,c=curves(300,0,Q(256))
    X=[[0]*81 for _ in range(2)]
    for m in range(3623,3740):
        r=price(Q(m,100),0,True)[0];w=price(Q(m+1,100),0,True)[1]
        for e in range(2):
            for i in range(81):
                x=r*i+w*e
                X[e][i]=max(X[e][i],x-interp(a,c[e],x))
    print('Saving increments at 80, units 1e-8',*[v[-1]-80*S for v in X])
    return [[Q(x,S) for x in row] for row in X]
if __name__=='__main__': enhanced()
