from pathlib import Path
import sys
root=Path(__file__).resolve().parent.parent
sys.path[:0]=[str(root/'ix_paths'),str(root/'ks_path/endpoint')]
from verify import Q,upper,check,exp_lo,exp_hi
from pv import verify as payroll
from common import price,S
b,g=Q('.036'),Q('.039')
v=Q('.000032')
check(Q('.36')*Q('.966')**350+Q('.000001')/Q('.034')<v)
margins=[exp_lo(Q('3.755')-v)-Q('42.73'),Q('42.95')-exp_hi(Q('3.76')+v),exp_lo(Q('3.755')-Q('.0051')/Q('.035')-v)-Q('36.93')]
check(min(margins)>0)
print('Three cells lower G, upper G, lower B margins in 1e-10',*[x*10**10//1 for x in margins])
check(Q(7,8)**2990*Q(1,8)**301/3290>Q(1,10**450))
v=Q('.0000007')
check(Q('.36')*Q('.966')**400+Q('.00000001')/Q('.034')<v)
check(exp_hi(Q('3.6137'))<Q('37.104'))
check(exp_lo(Q('3.7507')-v)>Q('42.54'))
check(exp_hi(Q('3.76789')+v)<Q('43.31'))
check(Q('37.104')*exp_lo(-v)>Q('37.10'))
for L,U,k,h in [('36.23','36.61','36.23','36.60'),('36.59','36.91','36.60','36.90'),('36.89','37.11','36.90','37.104')]:
    check((L=='36.23' or Q(k)*exp_lo(-v)>Q(L)) and Q(h)*exp_hi(v)<Q(U))
check(Q(7,8)**1000>Q(1,10**58) and 8**2002<10**1808)
check(2640*58+1808+7+16<2*77476)

Z=Q('3.7507')
top=max(upper(x,b*(Z-x),g,b,1,Z) for x in [Q(j,10000) for j in range(36137,37508)])
check(Q('.99')*exp_lo(-Q('.64')*Q('3.76'))>Q('.078'))
check(Q('1.052592')*exp_hi(-Q('.64')*Q('3.61'))<Q('.108'))
check(Q('.99')*(Q('.975')+Q('.36')*Q('.078'))>Q('.99'))
check(g*(Z-Q('3.6137'))<Q('.006') and exp_hi(Q('.006'))<Q('1.007'))
check(Q('1.053')*exp_lo(-Q('.006'))-(Q('.07')+Q('.875')*(1-g)*Q('1.007'))/Q('.99')>0)
err=Q('.2')/(8*10**8)+Q('.4')*v+Q('2.1')*Q('.00000001')
check(top+err<-Q('.0000024'))
print('Switch margin in 1e-10',(-top-err)*10**10//1)
eta=Q('.00017')
check(Q(99,100)*price('37.11',0)[0]/S>1+eta)
check(Q(2000)/Q('1.006')**2000<Q('.02'))
check(Q('.06')*((1+eta)**9600-1)-Q('.246')>4*eta)
check(Q(43,45)**15>Q(1,2) and (1+eta)**4080>2)
check(Q('.9')*4*2**4>Q('50.9'))
check(400+9600+644*4080+2000<=2640000)
print('Cohort endpoint lower 57.6, horizon',400+9600+644*4080+2000)
for bottom,start in [('36.23','36.61'),('36.59','36.91'),('36.89','37.11')]:
    import contextlib,io
    with contextlib.redirect_stdout(io.StringIO()) as out:
        payroll(bottom,start,"43.31")
    rows=out.getvalue().splitlines()
    check(int(rows[0].split()[-1])<299000000 and int(rows[1].split()[-1])>6020000)
    print(*rows,sep="\n")
