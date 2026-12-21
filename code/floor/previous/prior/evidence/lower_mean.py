import ix_paired.chain as c
F=[c.floor_table(i) for i in range(2)]
M=c.histogram(225,F)
x=sum((c.offset+j)*a for h in M for j,a in enumerate(h))
mu=c.Q(x,2*c.GRID*8**225)
c.check(mu>c.Q('3.67062'))
print('Mean log stock floor, units of 1e-9',mu*10**9//1)
