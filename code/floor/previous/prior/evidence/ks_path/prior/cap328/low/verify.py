from build import *
T=[[Q(3,5),Q(2,5)],[Q(2,45),Q(43,45)]]
def verify():
    raw=[list(map(int,s.split())) for s in Path('saving').read_text().splitlines()]
    need(len(raw)==592)
    for t,row in enumerate(raw):
        need(len(row)==324 and row[:2]==[3623+t%37,t//37])
    starts=[3623]*16
    print('A group, left, right, maximum drift x1e6 (up), margin x1e6 (down), unemployed gap x1e6 (down)')
    for line in Path('potentials').read_text().splitlines():
        lo,hi,b,i,d,*q=map(int,line.split())
        n=[68, 82, 94, 98, 102, 106, 110, 114, 118, 122, 126, 130, 138, 146, 160, 100][b]
        need(len(q)==2*n+6 and b in range(16) and d>=0 and starts[b]==lo<hi<=3660)
        starts[b]=hi
        g=[[Q(max(row[2+161*e+j] for row in raw if lo<=row[0]<hi and b==row[1]),S) for j in range(n+1)] for e in range(2)]
        gap=0 if b<15 else beta*pay(Q(lo,100),0)+99*rate(Q(hi,100),0)-g[0][100]-Q('3.283')
        if b==15:need(gap>Q('1.58'))
        else:
            need(0<=i<[36, 68, 82, 94, 98, 102, 106, 110, 114, 118, 122, 126, 130, 138, 146][b] and g[1][i]>=i)
            for j in range(i+1,n+1):
                g[1][j]=j+Q(n-j,n-i)*(g[1][i]-i)
        q=[Q(t,10**7) for t in q]
        vals=[q[:n+1],q[n+1:2*n+2]];m=q[2*n+2:2*n+4];B=q[2*n+4]
        need(B>0 and min(q)>=0)
        def V(e,x):
            if x>=n:return vals[e][n]+m[e]*(x-n)+B*(x-n)**2
            j=int(x)
            return vals[e][j]+(x-j)*(vals[e][j+1]-vals[e][j])
        def drift(e,x,y):
            return x+sum(T[e][j]*V(j,y) for j in range(2))-V(e,x)
        mx=Q(0)
        for e,dlt in enumerate([Q('-1.58'),Q(d,100000)]):
            v=vals[e]
            slopes=[y-x for x,y in zip(v,v[1:])]+[m[e]]
            need(min(slopes)>=0 and slopes==sorted(slopes))
            for j,y in enumerate(g[e]):mx=max(mx,drift(e,Q(j),y))
            if b==15:
                need(g[e][-1]-100<=dlt and dlt>=-2)
                for j in range(17):
                    a=100+Q(j,8)
                    mx=max(mx,drift(e,a,a+dlt)+B/256)
                need(1+2*B*dlt+sum(t*x for t,x in zip(T[e],m))-m[e]<=0)
        print(b,lo,hi,rnd(mx*10**6,True),rnd((Q(lo,100)-mx)*10**6),rnd(gap*10**6) if b==15 else 'n/a')
        need(mx<Q(lo,100))
    need(starts==[3660]*16)
if __name__=='__main__': verify()
