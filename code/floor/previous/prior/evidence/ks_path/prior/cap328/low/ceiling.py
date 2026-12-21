from build import *
u=[Q('327.3'),Q('325.84')]
k=Q('43.65')
for i in (0,1):
    r=sum(Q(7 if i==j else 1,8)*(u[j]+earn(k,j,1))/rate(k,j) for j in (0,1))
    print('cap',i,'millionths of room',rnd((u[i]-r)*10**6))
    need(u[i]>r)
