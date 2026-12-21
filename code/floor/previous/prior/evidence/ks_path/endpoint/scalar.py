from bands import *
c=Q("1.00004")
s=Q(".961")
r=Q(".966")
u=Q(".96608")
def margin(x,name):
 need(x>0)
 print(name,'floor in billionths',rnd(x*10**9))
def bp(m,l):
 margin((Q(m)**39-c**2000*Q(l)**39)/Q(m)**39,'B lower base '+m)
bp('36.23','36.10')
bp('37.304','37.22')
margin(Q('1.0024')**34-c**2000,'G lower displacement')
margin(Q('43.55')-g[0]*Q('1.0024'),'G minimum threshold')
margin(Q('43.64')*(1-s)-Q('43.55')*(c*c-s),'G upper ceiling')
margin(u-c*c*r,'B upper slope')
for m,l in [('36.75','36.85'),('37.304','37.395')]:
 margin(Q(l)*(1-u)-Q(m)*c*c*(1-r),'B upper base '+m)
margin(beta*price('37.396',0)[0]/S-1,'Cohort expansion')
for k in [Q("36.23"),Q("42.10")]:
 margin(Q('.95475')*F(k,1,False)-Q('.9485')-r*k-(1-r)*Q('42.10'),'G floor '+str(k))
margin((1/c**2-r)*Q('1.0024')-(1-r),'G level displacement')
margin(Q('43.26')-g[0]*Q('1.0024'),'G refined maximum')
