from savings import *
import common
def aggregate():
    common.b=Q('.04525')
    common.u=Q('.9375'),Q('.9485')
    for i in range(2):poly(i)
    need(Q('1.052591')**25<A[1]**25*L[1]**16<Q('1.052592')**25)
    need(F(Q(400),1,1)<400)
    small=Q('.0001')
    need(Q('.02')*F(small,0,0)>small)
    need(Q(4)**16<3**25 and Q('1.052592')-Q('.99')<Q('.08')*(Q('.99')-Q('.025')*3))
    need(beta*price(4,0)[0]>Q('1.08')*S)
    need(beta*price('37.397',0)[0]>S>beta*price('37.398',0,True)[0])
    for i,w in enumerate(('36.23','42.2')):
        for k in [Q(4),Q(w)]:
            need((1-common.b)*F(k,i,0)-common.u[i]>k)
    need((1-common.b)*Q('.062591')>common.u[1]-common.u[0])
    print('Aggregate checks passed.')
def test(n):

    T=[[Q(1,3),Q(2,3)],[Q(1,36),Q(35,36)]] if n else [[Q(3,5),Q(2,5)],[Q(2,45),Q(43,45)]]
    s=[[Q(int(x),S) for x in row] for row in savings(n)]
    h=Q(1,8)
    if not n:
        vals=list(zip(*[[Q(int(x),10**6) for x in line.split()] for line in open('potential.txt')]))
        B=Q(12)
        m=[row[-1] for row in vals]
        for row in vals:
            need(len(row)==1602 and row[0]>=0)
            slopes=[(row[i+1]-row[i])/h for i in range(1600)]+[row[-1]]
            need(min(slopes)>=0 and slopes==sorted(slopes))
        def V(e,x):
            need(x>=0)
            if x>=200:return vals[e][1600]+m[e]*(x-200)+B*(x-200)**2
            j=x//h
            return vals[e][j]+(x/h-j)*(vals[e][j+1]-vals[e][j])
    else:
        B,l,r,w=next([Q(int(x),10**6) for x in row[1:]] for row in map(str.split,open('coefs.txt')) if int(row[0])==n)
        need(min(B,l,r,w)>=0)
        def V(e,x):return B*x*x+(l,r)[e]*x+w*e
        m=[400*B+l,400*B+r]
    def drift(e,x,y):
        return x+sum(T[e][j]*V(j,y) for j in range(2))-V(e,x)
    bound=max(drift(e,i*h,y) for e in range(2) for i,y in enumerate(s[e]))
    for e in range(2):
        diff=s[e][-1]-200
        need(diff>=-Q('2.5') or n>0)
        need(1+2*B*diff+sum(q*v for q,v in zip(T[e],m))-m[e]<=0)
        if not n:
            need(1+2*B*diff+sum(q*v for q,v in zip(T[e],m))-m[e]<-Q('.15'))
            need(diff>[Q('-2.4'),Q('.2')][e])
            print("Slope and tail test",e,"offset (1e-8)",int(diff*S))
            bound=max(bound,max(drift(e,200+i*h,200+i*h+diff) for i in range(21)))
    bound+=B*h*h/4
    print('Band',n,'drift upper bound rounded up in units of .0001',rnd(bound*10000,True),flush=True)
    need(bound<(g[n-1] if n else levels(0)[0]))
if __name__=='__main__':
    aggregate()
    for n in range(11,len(g)):test(n)
    print('All drift checks passed.')
