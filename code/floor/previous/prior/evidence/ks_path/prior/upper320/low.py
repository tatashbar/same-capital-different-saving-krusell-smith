from fractions import Fraction as Q
k=Q('36.95')
for i,L in enumerate([Q('232.8'),Q('234.6')]):
 d=k-Q('36.23')
 h=Q(230287+i*1855,1000)+Q(35527-i*37,10000)*d-Q(2679-i*8,100000)*d**2+Q(266-i,1000000)*d**3
 if h<=L: raise ArithmeticError
 print(i,'minimum H, millionths',h*10**6//1)
