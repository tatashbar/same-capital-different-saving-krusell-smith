from certify import *
def logup(t):
    z=(t-1)/(t+1)
    need(0<=z<1)
    return 2*sum(z**(2*i+1)/(2*i+1) for i in range(12))+2*z**25/(25*(1-z*z))
def ln(k):
    return 5*logup(Q(2))+logup(k/32)
def verify(curves):
    cols=list(zip(*(list(map(int,s.split())) for s in Path('pot.txt').read_text().splitlines())))
    n=1000
    step=S//5
    need(len(cols)==4)
    for v in cols:
        need(len(v)==n+1)
        diff=[x-y for x,y in zip(v[1:],v)]
        need(0<=min(diff) and max(diff)<=step and diff==sorted(diff))
    need(D==11520)
    pv=[[sum(w*x for w,x in zip(row,u)) for u in zip(*cols)] for row in W]
    def val(row,a):
        t,u=divmod(a,step)
        if t>=n:return row[-1]+D*(a-step*n)
        return row[t]-((row[t]-row[t+1])*u//step)
    out=[]
    for h in range(1811,2545):
        k=Q(h,50)
        j=k+Q(1,50)
        row=[]
        for i,m in enumerate([10,4]):
            r=price(k,i,True)[0]
            y=price(j,i,True)[1]
            theta=100*S-99*r
            valmax=[]
            for e in (0,1):
                c=2*i+e
                zz=iter(map(int,curves[4*(h-1800)+c].split()))
                low=Line(list(zip(zz,zz)))
                low.lowercheck()
                v=cols[c]
                a=pv[c]
                M=[-10**40]*len(grid)
                for t in range(n+1):
                    x=(r*t+4)//5+e*y
                    q=low.down(x)
                    for f,alpha in enumerate(grid):
                        g=x-(1000-alpha)*q//1000
                        z=(val(a,g)-D*v[t])*500+D*theta*t
                        if z>M[f]:M[f]=z
                valmax.append(M)
            drift=[Q(m*b+(100-m)*g,100*D*500*S)-theta*(k if theta>=0 else j)/(100*S) for b,g in zip(*valmax)]
            row.append(drift)
        out.append([ln(j),*row])
    return out
grid=[0,5,10,20,40,80,160,410]
def report(out):
    for slope in (Q('.86'),):
        C=[[max(x[0]+x[i][j]/slope for x in out) for j,a in enumerate(grid)] for i in (1,2)]
        for row in C:print([rnd(c*10**6,True) for c in row])
        for eta in [36]:
            def top(row):
                def pair(l,h,b,c):
                    l,h=Q(l,1000),Q(h,1000)
                    r=(c-b)/(h-l)
                    x=max(l,min(h,r/(2*eta)))
                    return b+r*(x-l)-eta*x*x
                return max(pair(*w) for w in zip(grid,grid[1:],row,row[1:]))
            vals=list(map(top,C))
            need(vals[0]<=Q("3.662664") and vals[1]<=Q("3.765651"))
            need(sum(vals)/2+eta*Q(".00950")**2<Q("3.71741"))
            print(eta,*[rnd(c*10**6,True) for c in vals],rnd((sum(vals)/2+eta*Q('.00950')**2)*10**6,True))
if __name__=='__main__':
    import sys
    report(verify(Path(sys.argv[1]).read_text().splitlines()))
