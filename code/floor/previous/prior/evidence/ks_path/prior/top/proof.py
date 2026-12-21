from build import *
def margin(name,v):
    need(v>0)
    print(name, 'margin in millionths rounded down',v*10**6//1)
def payrolltest():
    H=[Q(350),Q('348.7')]
    hi=Q('44.3')
    for i in range(2):
        margin('Wage ceiling '+str(i),H[i]-sum(Q(7 if i==j else 1,8)*(Q('.64')*output_bounds(hi,j)[1]+H[j])/xx(price(hi,j)[0]) for j in range(2)))
    for i in range(2):
        d=sum((P[2*i][2*j]-P[2*i+1][2*j])*(Q('2.76')+[Q(3),Q('1.8')][j]) for j in range(2))
        margin('Individual value difference '+str(i),[Q(3),Q('1.8')][i]-d)
    margin('Terminal harmonic residual',Q('3.6')-(Q(350)+3+Q('2.76'))/99)
def verify(L,U):
    a=Q('43.47');top=Q('44.3');z=Q('42.2');g=Q('43.25')
    def lower(k,i):
        r,w=price(k,i)
        return k*xx(r)/100+[Q('.90'),Q('.96')][i]*xx(L[2*i+1].down(w))
    for i in range(2):
        margin('Predecessor above 42.2 '+str(i),a-F(z,i,True)+lower(36,i))
        margin('Gross return above one '+str(i),xx(price(top,i)[0])-1)
        margin('Wage upper '+str(i),Q('2.76')-xx(price(top,i,True)[1]))
    margin('Initial stock ceiling',top-F(g,1,True)+lower(z,1))
    cash=price(z,1)[1]
    margin('Current employed saving',xx(cash-U[3].upper(cash))-Q('.9'))
    payrolltest()
    q=[price(a,j,True)[0] for j in range(2)]
    r=[price(top,j)[0] for j in range(2)]
    y=[price(a,j)[1] for j in range(2)]
    Y=[price(top,j,True)[1] for j in range(2)]
    def bounds(v,l,h):
        i=v//2
        lo=xx(L[v].down(r[i]*l//100+y[i]*(v%2)))/(beta*xx(q[i]))
        hi=xx(U[v].upper((q[i]*h+99)//100+Y[i]*(v%2)))/(beta*xx(r[i]))
        return lo,hi
    def deficit(values,e):
        p=P[2+e]
        return sum(x*j for x,j in zip(values,p))-(1/sum(j/x for x,j in zip(values,p)) if min(values)>0 else 0)
    peaks=[(Q(-1),0)]*2
    def test(box,l):
        for v in product(*box):
            for e in range(2):
                if e==1 and l<90:continue
                peaks[e]=max(peaks[e],(deficit(v,e),l))
    mesh=list(range(0,201,5))+list(range(210,501,10))+list(range(525,2001,25))+list(range(2050,8001,50))
    for l,h in zip(mesh,mesh[1:]):
        test([bounds(v,l,h) for v in range(4)],l)
    for v in range(4):
        margin('Lower tail residual '+str(v),bounds(v,8000,8000)[0]-Q(80,99)-Q('1.9'))
    test([(Q(80,99)+Q('1.9'),Q(80,99)+Q('3.6'))]*4,8000)
    for e,(d,l) in enumerate(peaks):
        print('Parent',e,'maximum millionths rounded up',rnd(d*10**6,True),'at lower endpoint in hundredths',l)
    up=Q('.04')*peaks[0][0]+Q('.96')*peaks[1][0]
    need(up<Q('.19'))
    margin('Aggregate loss max',Q('.19')-up)
    child=sum(Q(1 if j==0 else 7,8)*(F(a,j,0)-a)/(beta*xx(q[j])) for j in range(2))
    margin('Contradiction at 43.47',child-Q('.19')-(F(g,1,True)-a))
if __name__=='__main__':
    _,L,U=build(); verify(L[0],U)
