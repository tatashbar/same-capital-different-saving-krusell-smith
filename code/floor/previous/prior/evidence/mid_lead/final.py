from interval import Q,check,S
from proof import delta,z
def up(a):
    return -((-a*10**6)//1)
check(max(abs(Q(v,S)-Q("3.748562456275")) for v in (z.l,z.u))<Q(1,10**12))
check(max(abs(Q(v,S)-Q(".005188436020")) for v in (delta.l,delta.u))<Q(1,2*10**12))
K=Q('40.456720625749')
old=895*(K-39)-Q('209.5')
new=Q('1546.017')+Q('818.708244')*(K-Q('41.1'))
print('via mean stock old/new millionths of ppm',up(old),up(new))
check(old<Q('1094.265') and new<Q('1019.359'))
check(Q(2859)/Q('3.366388')<Q('849.28'))
check(Q(1163)/Q('.128410')<9057 and Q(3583,1601)<Q('2.238'))
print('Ratios and log brackets verified')
