from check import Q,P,S,logmid,sec,need,high
m=Q('3.698149057834')
s=[Q('.03304'),Q('.0358')]
d=[Q('.035'),Q('.037')]
A=[Q('.99')**25,Q('1.01')**25*Q(16,15)**16]
top=[]
for i in (0,1):
    z=logmid([Q('36.61'),Q('42.46')][i])
    c=Q(-2)
    for t in range(1811,2546):
        k=Q(t,50)
        x=logmid(k)
        p=d[i]*(z-x)
        H=sum(Q(a,10**12)*((k-45)/9)**j for j,a in enumerate(P[i]))
        F=Q('.975')+sec(A[i]*k**-16,25)-H/k
        y=logmid(F)
        c=max(c,max(-p,p-2*y)-s[i]*(x-m))
    top.append(c+Q(10,S)+Q('.0033')*Q('.02')**2/8)
need(Q('.08')/36**2+2*Q('.0016')<Q('.0033'))
bound=sum(top)/2+Q(3,2)*(s[1]-s[0])*Q('.003583')
print('Intercepts, up in billionths',*[high(x*10**9) for x in top])
print('Mean absolute log error, up in billionths',high(bound*10**9))
need(bound<Q('.001163'))
