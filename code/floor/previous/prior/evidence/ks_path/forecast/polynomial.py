from common import *
coeff=[[30441808,4324611,-148811,16176,-2257,362,-53],[30660267,4333340,-149583,16281,-2272,368,-56]]
def V(x,i):
    z=(x-44)*Q(1,10)
    a=Q(0)
    for c in reversed(coeff[i]):a=a*z+c
    return a/10**7
def certify():
    for i,row in enumerate(coeff):
        D=sum(k*abs(x) for k,x in enumerate(row) if k>=2)
        E=sum(k*(k-1)*abs(x) for k,x in enumerate(row) if k>=3)
        need(row[0]-sum(map(abs,row[1:]))>0 and row[0]+sum(map(abs,row[1:]))<4*10**7)
        need(row[1]-D>39*10**5 and row[1]+D<48*10**5)
        need(2*row[2]+E<0 and 2*abs(row[2])+E<5*10**5)
        need(price(36,i,True)[0]<102000000 and price(53,i)[0]>99000000)
        need(F(36,i,0)-V(36,i)>=36 and F(53,i,1)-V(53,i)<=53)
        best=Q(1)
        for t in range(1800,2651):
            k=Q(t,50)
            q=F(k,i,True)-V(k,i)
            vals=[S*V(q,j)/(beta*price(q,j)[0]) for j in range(2)]
            eps=V(k,i)-(7*vals[i]+vals[1-i])/8
            best=min(best,eps)
        print('grid slack billionths',i,rnd(best*10**9))
        need(best>Q('0.0000003'))
if __name__=='__main__':certify()
