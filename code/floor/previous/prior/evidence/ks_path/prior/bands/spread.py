from ceiling import *
def spread():
    with open('upper.dat') as f:
        H=Q(next(f))
        g=[parse(l) for l in f]
    need(H<=Q('91.75'))
    with open('floors.out') as f:L=[parse(next(f)) for _ in range(4)]
    for i in range(2):
        need(price(36,i)[1]>=254000000 and price(H,i)[0]>=99000000)
        need(price(36,i,True)[0]<=101400000)
        need(evalL(L[2*i],99000000)>=40000000)
        need(evalL(L[2*i+1],254000000)>=150000000)
        X,Y=g[2*i]
        need(X[500]-Y[500]==S and Y[500]<=105000000)
    Qij=lambda i,j:Q(7 if i==j else 1,8)
    def pu(i,e,j):return P[2*i+e][2*j]/Qij(i,j)
    def delta(i,j):return pu(i,0,j)-pu(i,1,j)
    w=[Q('.0254')]*2
    for t in range(10):
        w=[Q('.0254')+1/sum(Qij(i,j)*Q('1.014')*(1/w[j]+Q('2.5'))/delta(i,j) for j in range(2)) for i in range(2)]
        w=[Q(rnd(x*S),S) for x in w]
        need(max(w)<Q('.1'))
    print('Lower consumption spreads',w)
    wmin=[Q('.042'),Q('.036')]
    need(all(x>=y for x,y in zip(w,wmin)))
    def correction(i,j):
        v=[]
        for e in range(2):
            p=pu(i,e,j)
            v.append(min(p*(1-p),(1-p)**2))
        return wmin[j]**2*min(v)/(Q('3.2')*beta*Q('1.014'))
    cut=[rnd(S*sum(Qij(i,j)*correction(i,j) for j in range(2))) for i in range(2)]
    print('Idiosyncratic Jensen correction in units of 1e-8',cut)
    return cut
if __name__=='__main__':spread()
