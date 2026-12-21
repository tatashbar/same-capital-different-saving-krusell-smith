from gen import *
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
            theta=100*S-99*r-max(0,2000-h)*10000
            valmax=[]
            for e in (0,1):
                c=2*i+e
                zz=iter(map(int,curves[4*(h-1800)+c].split()))
                low=Line(list(zip(zz,zz)))
                low.lowercheck()
                v=cols[c]
                a=pv[c]
                M=None
                for t in range(n+1):
                    x=(r*t+4)//5+e*y
                    g=x-low.down(x)
                    z=(val(a,g)-D*v[t])*500+D*theta*t
                    if M is None or z>M:M=z
                valmax.append(Q(M,D*500*S))
            drift=(m*valmax[0]+(100-m)*valmax[1])/100-theta*(k if theta>=0 else j)/(100*S)
            row.append(drift)
        out.append([ln(j),*row])
    return out
def report(out):
    for s in [Q(86,100),Q(84,100),Q(88,100)]:
        c=[max((line[i]/s+line[0],t+1811) for t,line in enumerate(out)) for i in (1,2)]
        print(s,[(rnd(hi*10**6,True),t) for hi,t in c],rnd(sum(hi for hi,t in c)*500000,True))
if __name__=='__main__':
    rows=verify(cash().splitlines())
    report(rows)
    need(all(x+b/Q('.86')<=Q('3.677924') and x+g/Q('.86')<=Q('3.783193') for x,b,g in rows))
