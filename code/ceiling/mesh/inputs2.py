from conditioned import *
from bisect import bisect_right
from sys import argv
def lc(x,tab):
    u,v=tab
    i=bisect_right(u,x)-1
    need(i>=0 and i+1<len(u))
    return v[i]+(v[i+1]-v[i])*(x-u[i])//(u[i+1]-u[i])
def curve(s):
    f=list(map(int,s.split()))
    need(len(f)%2==0)
    return f[::2],f[1::2]
def make(cashfile,N):
    lines=[curve(s) for s in open(cashfile)]
    need(len(lines)==151*4)
    U,line=cash_upper(filename='improved.csv',H=Q('50.3'),steps=160)
    for h in range(1811,2515):
        a,b=Q(h,50),Q(h+1,50)
        l=h//5-360
        x=Q(h//5,10)
        w1=(a**8-x**8)/((x+Q(1,10))**8-x**8)
        w2=(b**8-x**8)/((x+Q(1,10))**8-x**8)
        need(0<=w1<w2<=1)
        for i in range(2):
            r,y=price(a,i,True)[0],price(b,i,True)[1]
            t,z=price(b,i)[0],price(a,i)[1]
            print(h,i,r,y,t,z)
            for e in range(2):
                j=2*i+e
                g=[]
                for n in range(200*N+1):
                    X=(r*n+N-1)//N+e*y
                    u,v=[lc(X,lines[(l+h1)*4+j]) for h1 in (0,1)]
                    w=w1 if v>=u else w2
                    g.append(X-u-(v-u)*w.numerator//w.denominator)
                caps=[line(b,j,(2*n+1)*t//(2*N)+z*e) for n in range(200*N)]
                d=[]
                for n in range(200*N+1):
                    X=t*n//N+e*z
                    d.append(min((S-m)*X//S-C for m,C in caps[max(n-1,0):n+1]))
                start=max([n for n,xx in enumerate(d) if xx<0],default=-2)+1
                d=[xx if n>start else 0 for n,xx in enumerate(d)]
                d=list(reversed(np.minimum.accumulate(d[::-1])))
                g=list(np.maximum.accumulate(g))
                print(*g,*d)
if __name__=="__main__":make(argv[1],int(argv[2]))
