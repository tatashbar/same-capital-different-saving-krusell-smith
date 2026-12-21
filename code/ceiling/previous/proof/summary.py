"""Independent integer scale and margin audit of the two transcripts."""
from pathlib import Path
from fractions import Fraction as F
from math import ceil
import re
tex=Path('../KS_Dynamics.tex').read_text()
S=10**13
for name,nk,ns,goal in [('fitted',8,224,1424),('adjusted',12,320,1144)]:
    rows=Path(name+'.out').read_text().splitlines()
    assert rows[0]==f'witness {name}.txt scale {S} cells 704 subdivisions {nk} {ns}'
    file=Path(name+'.txt').read_text().splitlines()
    density,cost=map(int,file[0].split())
    f=F(cost,10**7)
    assert len(file)==15
    if name=='adjusted':
        assert density==2
        b,g=file[-2:]
        content=' '.join(tex.split())
        assert b in content and g in content
    d=F(1,50*nk)
    sk=ceil(S*5300*d*d/8)+ceil(S*F('.001')*401*d/2)+ceil(S*F('.074')*f*d/4)
    ss=ceil(S*61000*F(37,100*ns)**2/8)+S//5000
    a,b=[int(row.split()[4]) for row in rows[1:3]]
    upper=(a+b+1)//2+sk+ss
    assert all(str(x) in tex for x in (a,b,upper))
    assert [int(m) for m in re.findall(r'\d+',rows[3])]==[sk,ss,upper]
    assert (goal-1)**2*10**7<upper<goal**2*10**7
    print(name,'ceiling ppm',goal,'slack in 1e-7 squared ppm',goal**2*10**7-upper)
for table,ppm,v in [('barrier',1204,1450370),('revised_barrier',1167,1363456),('final_barrier',1140,1300153)]:
    lines=Path('../'+table+'/checked.txt').read_text().splitlines()
    miss=int(lines[5].split()[-1])
    for r in lines[-3:-1]: assert int(r.split()[-1])*100>miss
    assert v==int(lines[-1].split()[-1])>ppm**2
    print(table,'fitted squared ppm excess',v-ppm**2)
assert F('418.815')<1424/F('3.4')<F('418.825')
assert F('423.005')<1424/F('3.366388')<F('423.015')
