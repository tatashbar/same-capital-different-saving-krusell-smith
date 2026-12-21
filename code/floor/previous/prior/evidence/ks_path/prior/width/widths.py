from build import *
lev,L,U=build()
w=min(price(36,i)[1] for i in [0,1])
rho=min(price(120,i)[0] for i in [0,1])
masses=[(Q('.1'),Q('.9')),(Q('.04'),Q('.96'))]
p=[min(masses[i][1]*P[2*i+1][2*j+e]/(masses[j][e]*Q(7 if i==j else 1,8)) for i in range(2) for j in range(2)) for e in range(2)]
a=[0]
for t in range(1,11):
    x=rho*a[-1]//S+w
    a.append(min(x-U[e].upper(x) for e in (1,3)))
    need(a[-1]>=a[-2])
for i in range(2):
    for k in [Q(36)]:
        fac=L[lev.index(k)]
        def bound(e,x):
            y=rho*x//S
            return xx(fac[e+2*i].down(y+e*price(k,i)[1]))-xx(y)/100
        def avg(e):
            z=[bound(e,t) for t in a]
            need(z==sorted(z))
            return z[0]+sum((z[t]-z[t-1])*p[e]*p[1]**(t-1) for t in range(1,11))
        c=sum(masses[i][e]*avg(e) for e in range(2))
        R=Q('41.6')
        y=output_bounds(R,i)
        slope=Q('.9964')*alpha*y[1]/R-Q('.03475')
        need(slope<0)
        val=Q('.9964')*y[1]-Q('.03475')*R+(36-R)*(Q('.9964')*alpha*y[0]/R-Q('.03475'))-c
        print(i,'residual floor millionths',rnd(c*10**6),'jump upper millionths',rnd(val*10**6,True))
        need(val<Q('.89'))
for k in [Q('36.23'),Q('43.25')]:
    need(pp(k+Q('.89'),0)>k)
    print('floor above left endpoint, millionths',rnd((pp(k+Q('.89'),0)-k)*10**6))
