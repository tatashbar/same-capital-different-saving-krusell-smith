from core import *
def solve():
    arr=[tuple(map(int,line.split())) for line in Path('dynamic.txt').read_text().splitlines()]
    check(len(arr)==(H+1)*(M+1)*2 and all(0<=a<=H for a,e,h in arr))
    R=[reward(i,z-gap*B(Q(M-k,M)),delta) for i in range(2) for k in range(M+1)]
    def edges(n):
        h,v,u=arr[n]
        i,k=divmod(n//(H+1),M+1)
        t=(965-2*i)*k+i*37*M;l,r=divmod(t,1000)
        for j in [0,1]:
            for a,b in ((l,1000-r),(l+1,r)):
                if b:
                    yield ((M+1)*j+a)*(H+1)+h,b*(7 if i==j else 1),j,1000*a-t
    P=[sum(w*arr[m][1] for m,w,j,k in edges(n)) for n in range(len(arr))]
    G=999*S;Emax=0
    for n,(h,v,u) in enumerate(arr):
        node=n//(H+1);i=node//(M+1)
        val,g,a,w=R[node]
        err=B(Q(v,10**10))-B(Q(P[n]*(965-2*i),8000000*10**10))-h*g/2
        Emax=max(Emax,-err.l,err.u)
        gain=B.raw(val*h*500000,val*h*500000)
        for m,b,j,dk in edges(n):
            l,e,t=arr[m]
            _,_,a,w=R[m//(H+1)]
            cost=(a*l-w*tilt(i,j)**2*h/16000**2)/2-B(Q(P[m],8000*10**10))
            dx=gap*B(Q(dk*1000,M))
            miss=max(0,Q(h)-Q(1000*l,cap[i][j]))
            fee=B(Q(29*(L[i][j]-L0[i][j]),2*10**9)*miss)
            gain+=b*((B(Q(t-u,10**6))-cost*cost/2-fee-B(Q(e,10**10))*dx)/8000)
        G=min(G,gain.l)
    print('gain, residual scale',S,G,Emax)
    return Q(G,S),Q(Emax,S)

if __name__=='__main__':
    derivatives()
    G,res=solve()
    check((gap.u*1000)<149*S and Q('1.016')/Q('.992')/Q('36.23')<Q('.029'))
    check(Q('.965')**2+Q('.26')**2<1)
    check(100+Q(149000,2*M)/Q('.26')<900)
    penalty=120*(Q('.02')+Q('1.016')*Q('.03'))
    r=Q('3.480')
    margin=G-r*r/2-penalty*Q('.0009')*r-900*res
    print('margin at 3.480 in billionths',margin*10**9//1)
    check(margin>0)

